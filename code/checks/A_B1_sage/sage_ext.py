# sage_ext.py -- independent re-derivation of Branches A and B1 (Erdos #132, n = 11).
# Separate code (does not import or copy A_B1/).  Imported by drive.py
#
# Method: every base point lives in a cyclotomic field K = Q(zeta_N) with 4 | N (so i in K),
# all arithmetic exact in K.  For a base S with squared-distance set D(S) (4 values), a new point
# x may have at most ONE squared distance to S outside D(S).  Candidates:
#   (a) intersections of circle(p, r) and circle(q, s), p != q in S, r, s in D(S):
#       x = p + b (t + i u), b = q - p, t = (|b|^2 + r - s)/(2|b|^2), u^2 = w = r/|b|^2 - t^2 (real).
#       If w is a square in K, x in K.  If not, x is handled symbolically as A + B*sqrt(w)
#       (squared distances to S are A + sigma*B*sqrt(w) with A, B in K real): exact test,
#       such x is reported if it survives (it never does -- see output).
#   (b) circumcentres of all non-collinear triples of S.
# Exhaustiveness: let K_x = points of S at a distance in D(S), U_x = the rest (all at one value).
#   |K_x| >= 2  -> x lies on two circles of type (a).   |K_x| <= 1 -> |U_x| >= |S|-1 >= 7
#   concyclic points around x -> x is the circumcentre of 3 of them (type (b)).
# Signs of nonzero real algebraic numbers via ComplexIntervalField (certified); equalities exact.
from sage.all import *
import itertools, sys, time, json

CIF = ComplexIntervalField(300)


class Base:
    pass


def field(N):
    K = CyclotomicField(N)
    z = K.gen()
    I = z ** (N // 4)
    return K, z, I


def conj(a):
    return a.conjugate()


def sq(a):
    return a * a.conjugate()


def real_sign(w):
    """sign of a real element of K (exact zero test, interval sign otherwise)"""
    if w == 0:
        return 0
    prec = 300
    while True:
        v = ComplexIntervalField(prec)(w).real()
        if v > 0:
            return 1
        if v < 0:
            return -1
        prec *= 2
        if prec > 20000:
            raise RuntimeError("sign undecided")


def dist_set(P):
    return set(sq(a - b) for a, b in itertools.combinations(P, 2))


def mult_vector(P, decreasing=True):
    cnt = {}
    for a, b in itertools.combinations(P, 2):
        d = sq(a - b)
        cnt[d] = cnt.get(d, 0) + 1
    keys = sorted(cnt.keys(), key=lambda d: CIF(d).real().center(), reverse=decreasing)
    # certify the ordering is strict
    for k1, k2 in zip(keys, keys[1:]):
        s = real_sign(k1 - k2)
        assert s == (1 if decreasing else -1)
    return tuple(cnt[k] for k in keys), keys


def similar(P, Q):
    """exact similarity test for point lists in the same field"""
    if len(P) != len(Q):
        return False
    Qs = set(Q)
    p0, p1 = P[0], P[1]
    dp = p1 - p0
    for q0 in Q:
        for q1 in Q:
            if q0 == q1:
                continue
            dq = q1 - q0
            a = dq / dp
            if set(a * (p - p0) + q0 for p in P) == Qs:
                return 'direct'
            a = dq / conj(dp)
            if set(a * conj(p - p0) + q0 for p in P) == Qs:
                return 'reflect'
    return False


def candidates(S, D, K, I):
    """all x not in S with at most one squared distance to S outside D; returns dict x -> frozenset(outside)"""
    n = len(S)
    out = {}
    irr_surv = []
    stats = dict(circle_pairs=0, real_pts=0, irr_pts=0, tangent=0, circum=0)
    sqrt_cache = {}
    Sset = set(S)

    def test(x):
        if x in Sset or x in out:
            return
        o = set()
        for s in S:
            d = sq(x - s)
            if d not in D:
                o.add(d)
                if len(o) > 1:
                    return
        out[x] = frozenset(o)

    for i, j in itertools.combinations(range(n), 2):
        p, q = S[i], S[j]
        b = q - p
        d2 = sq(b)
        for r in D:
            for s in D:
                stats['circle_pairs'] += 1
                t = (d2 + r - s) / (2 * d2)
                w = r / d2 - t * t
                sg = real_sign(w)
                if sg < 0:
                    continue
                if sg == 0:
                    stats['tangent'] += 1
                    test(p + b * t)
                    continue
                if w not in sqrt_cache:
                    rts = w.sqrt(all=True, extend=False)
                    rts = [u for u in rts if u == conj(u) and real_sign(u) > 0]
                    sqrt_cache[w] = rts[0] if rts else None
                u = sqrt_cache[w]
                if u is not None:
                    stats['real_pts'] += 2
                    test(p + b * (t + I * u))
                    test(p + b * (t - I * u))
                else:
                    # x = p + b (t + I*sigma*sqrt(w)), sqrt(w) not in K
                    stats['irr_pts'] += 2
                    for sigma in (1, -1):
                        o = set()
                        ok = True
                        for s0 in S:
                            a = p - s0
                            A = sq(a + b * t) + d2 * w
                            ab = a * conj(b)
                            B = (ab - conj(ab)) / I  # = 2 Im(a conj b)
                            val = (A, sigma * B)
                            if B == 0 and A in D:
                                continue
                            o.add(val)
                            if len(o) > 1:
                                ok = False
                                break
                        if ok:
                            irr_surv.append((p, q, r, s, sigma, w))
    for a, b, c in itertools.combinations(S, 3):
        den = conj(a) * (b - c) + conj(b) * (c - a) + conj(c) * (a - b)
        if den == 0:
            continue
        o = (sq(a) * (b - c) + sq(b) * (c - a) + sq(c) * (a - b)) / den
        stats['circum'] += 1
        test(o)
    return out, irr_surv, stats


def extensions(S, D, cand, m):
    """all m-subsets X of cand with |D(S u X)| <= |D|+1; returns list of (X, delta-set)"""
    xs = list(cand.keys())
    nc = len(xs)
    # pairwise data
    pair_out = {}
    for i in range(nc):
        oi = cand[xs[i]]
        for j in range(i + 1, nc):
            o = oi | cand[xs[j]]
            if len(o) > 1:
                continue
            d = sq(xs[i] - xs[j])
            if d not in D:
                o = o | {d}
            if len(o) > 1:
                continue
            pair_out[(i, j)] = o
    res = []
    if m == 2:
        for (i, j), o in pair_out.items():
            res.append(((xs[i], xs[j]), o))
        return res
    assert m == 3
    adj = {}
    for (i, j) in pair_out:
        adj.setdefault(i, set()).add(j)
    for (i, j), o in pair_out.items():
        for k in adj.get(j, ()):
            if k in adj.get(i, ()) and (i, k) in pair_out:
                oo = o | pair_out[(i, k)] | pair_out[(j, k)]
                if len(oo) <= 1:
                    res.append(((xs[i], xs[j], xs[k]), oo))
    return res


def axial(K, coords):
    z = K.gen()
    N = K._n()
    e = z ** (N // 6)  # e^{i pi/3}
    return [K(x) + K(y) * e for (x, y) in coords]


def build_bases():
    bases = {}
    # 9-point types
    K12, z12, I12 = field(12)
    H = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    T1c = H + [(1, 1), (-1, 2)]
    T2c = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 2), (1, 1), (2, 0), (1, -1), (0, -1)]
    bases['T1'] = (12, axial(K12, T1c), T1c)
    bases['T2'] = (12, axial(K12, T2c), T2c)
    s3 = z12 + z12 ** 11
    assert s3 ** 2 == 3
    w3 = z12 ** 4
    Cc = []
    Cp = []
    for lab, a in (('1', K12(1)), ('1+r3', 1 + s3), ('-(2+r3)', -(2 + s3))):
        for j in range(3):
            Cp.append(a * w3 ** j)
            Cc.append((lab, j))
    bases['C'] = (12, Cp, Cc)
    K36, z36, _ = field(36)
    bases['R9'] = (36, [z36 ** (4 * k) for k in range(9)], ['z9^%d' % k for k in range(9)])
    return bases


def sporadic8():
    out = {}
    K8, z8, _ = field(8)
    out['R8'] = (8, [z8 ** k for k in range(8)], ['z8^%d' % k for k in range(8)])
    K28, z28, _ = field(28)
    out['R7+'] = (28, [z28 ** (4 * k) for k in range(7)] + [K28(0)], ['z7^%d' % k for k in range(7)] + ['0'])
    K12, z12, I12 = field(12)
    s3 = z12 + z12 ** 11
    h = s3 / 2
    sqp = [K12(0), K12(1), 1 + I12, I12,
           QQ(1) / 2 - h * I12, 1 + h + I12 / 2, QQ(1) / 2 + (1 + h) * I12, -h + I12 / 2]
    out['SqApex'] = (12, sqp, ['0', '1', '1+i', 'i', 'apexS', 'apexE', 'apexN', 'apexW'])
    return out


def W_sets(K):
    W1 = [(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 0), (2, 1), (3, -1)]
    W2 = [(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 0), (3, -1), (3, 0)]
    W3 = [(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 1), (3, -1), (3, 0)]
    # note.tex embedding (a,b) -> a + b e^{i pi/3}
    return {'W1': axial(K, W1), 'W2': axial(K, W2), 'W3': axial(K, W3)}


def classify11(P, N):
    if N % 3 != 0:
        return 'field-has-no-zeta3(?)'
    K = CyclotomicField(N)
    Ws = W_sets(K)
    hits = [nm for nm, Wp in Ws.items() if similar(Wp, P)]
    return ','.join(hits) if hits else 'NONE'


def fmt(x):
    return str(x).replace(' ', '')
