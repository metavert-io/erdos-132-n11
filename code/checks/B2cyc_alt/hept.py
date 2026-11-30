# Independent verifier for the B2-cyc heptagon claim (separate code and model from B2cyc/).
# Model: u_i = e^{i alpha_i} (alpha_i = angle at p_i between its D-neighbours p_{i+3}, p_{i+4}).
# Star walk q_j = p_{3j mod 7}; step directions w_0 = 1, w_{j+1} = -w_j / u_{3(j+1)}.
# Closure sum_j w_j = 0 (and its conjugate, u -> 1/u), prod u_i = -1 (=> sum alpha = pi given ranges).
# Squared side p_{i+3}p_{i+4}: 2 - u_i - 1/u_i.  Squared short diagonal p_{m+4}p_{m+6}:
# 3 - (u_m+1/u_m) - (u_{m+3}+1/u_{m+3}) + (u_m u_{m+3} + 1/(u_m u_{m+3})).
# Method: per angle-partition class (D7), label each of the 7 short diagonals by a side value or a
# "new" value (<= B values total), add the equations one by one, prune when the ideal is (1)
# (Groebner basis test), and at the leaves (all 7 labelled) solve exactly by triangular
# decomposition (Sage variety over QQbar), then check |u|=1 and 0<alpha<pi/3 exactly.
import sys, time, itertools
from sage.all import QQ, QQbar, PolynomialRing, ideal, Integer

def rgs(n, kmax):
    out = []
    def rec(prefix, m):
        if len(prefix) == n:
            out.append(tuple(prefix)); return
        for v in range(min(m + 1, kmax)):
            rec(prefix + [v], max(m, v + 1))
    rec([], 0)
    return out

def canon(lab):
    mp = {}; res = []
    for v in lab:
        if v not in mp: mp[v] = len(mp)
        res.append(mp[v])
    return tuple(res)

def d7_images(lab):
    n = 7; imgs = []
    for s in range(n):
        for refl in (False, True):
            new = [None] * n
            for i in range(n):
                g = ((-i) if refl else i) + s
                new[g % n] = lab[i]
            imgs.append(canon(new))
    return imgs

def classes(kmax):
    seen = set(); reps = []
    for lab in rgs(7, kmax):
        c = min(d7_images(lab))
        if c not in seen:
            seen.add(c); reps.append(c)
    return sorted(reps, key=lambda l: (max(l) + 1, l))

def model(lab):
    k = max(lab) + 1
    R = PolynomialRing(QQ, ['x%d' % b for b in range(k)] + ['z'], order='degrevlex')
    xs = R.gens()[:k]; z = R.gens()[k]
    F = R.fraction_field()
    u = [xs[lab[i]] for i in range(7)]
    st = [(3 * l) % 7 for l in range(1, 7)]  # 3,6,2,5,1,4
    C = sum((-1) ** j * prod_(u[st[l - 1]] for l in range(j + 1, 7)) for j in range(7))
    Cb = sum((-1) ** j * prod_(u[st[l - 1]] for l in range(1, j + 1)) for j in range(7))
    P = prod_(u) + 1
    Z = z * prod_(xs) - 1
    base = [R(C), R(Cb), R(P), Z]
    side = [F(2) - F(xs[b]) - 1 / F(xs[b]) for b in range(k)]
    def tval(m):
        a = F(u[m]); c = F(u[(m + 3) % 7])
        return F(3) - (a + 1 / a) - (c + 1 / c) + (a * c + 1 / (a * c))
    diag = [tval(m) for m in range(7)]
    return R, xs, base, side, diag

def prod_(it):
    r = Integer(1)
    for v in it: r = r * v
    return r

def num(f):
    return f.numerator()

def is_unit_ideal(I):
    return I.groebner_basis() == [1] or list(I.groebner_basis()) == [I.ring()(1)]

import os
# Leaf threshold: a zero-dimensional node whose ideal has vector-space dimension <= VMAX becomes a leaf
# and is solved exactly.  Any value gives the same points; small leaves keep the exact solves fast
# (VMAX = 8 is the value of the reference run).
VMAX = int(os.environ.get("VMAX", "8"))
def search(lab, B, log):
    """Return list of leaf results for partition lab, bound B on #distinct non-diameter values."""
    R, xs, base, side, diag = model(lab)
    k = len(xs)
    if k > B:
        return [], 0
    nnew = B - k
    leaves = []
    nodes = [0]
    def rec(m, eqs, labels, newfirst):
        nodes[0] += 1
        I = R.ideal(base + eqs)
        if is_unit_ideal(I):
            return
        d = I.dimension()
        if d == 0:
            vd = I.vector_space_dimension()
            if vd <= VMAX or m == 7:
                leaves.append((list(labels), I))
                return
        if m == 7:
            leaves.append((list(labels), I))
            return
        opts = [('s', b) for b in range(k)] + [('n', j) for j in range(len(newfirst))]
        if len(newfirst) < nnew:
            opts.append(('n', len(newfirst)))
        for o in opts:
            if o[0] == 's':
                e = num(diag[m] - side[o[1]])
                rec(m + 1, eqs + ([R(e)] if e != 0 else []), labels + [o], newfirst)
            else:
                j = o[1]
                if j < len(newfirst):
                    e = num(diag[m] - diag[newfirst[j]])
                    rec(m + 1, eqs + ([R(e)] if e != 0 else []), labels + [o], newfirst)
                else:
                    rec(m + 1, eqs, labels + [o], newfirst + [m])
    rec(0, [], [], [])
    return leaves, nodes[0]

COUNTCHK = [0]
def analyse_leaf(lab, I, R, xs, side, diag, B):
    """Exact solve of a leaf ideal. Returns (dim, list of valid real solutions with value data)."""
    d = I.dimension()
    if d > 0:
        return d, None
    k = len(xs)
    V0 = I.variety(QQbar)
    V = []
    for pt in V0:
        key = [pt[R.gen(b)] for b in range(k)]
        if not any(all(a == c for a, c in zip(key, [q[R.gen(b)] for b in range(k)])) for q in V):
            V.append(pt)
    nrad = I.radical().vector_space_dimension()
    if nrad != len(V):
        print('   !!! VARIETY COUNT MISMATCH (distinct points vs vdim radical)', len(V), nrad, flush=True)
    else:
        COUNTCHK[0] += 1
    sols = []
    half = QQbar(1) / 2
    for pt in V:
        uv = [pt[R.gen(b)] for b in range(k)]
        ok = all(v * v.conjugate() == 1 for v in uv)
        if not ok:
            sols.append(('offtorus', uv, None)); continue
        inr = all(v.imag() > 0 and v.real() > half for v in uv)
        vals = [ev(f, R, uv) for f in side + diag]
        distinct = []
        for v in vals:
            if not any(v == w for w in distinct):
                distinct.append(v)
        sols.append(('torus' if inr else 'torus_outofrange', uv, (vals, distinct)))
    return 0, sols

def ev(f, R, uv):
    k = len(uv)
    pt = list(uv) + [QQbar(1) / prod_(uv)]
    n = f.numerator(); dn = f.denominator()
    return QQbar(n(*pt)) / QQbar(dn(*pt))
