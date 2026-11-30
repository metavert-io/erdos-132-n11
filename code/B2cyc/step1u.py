"""Erdos #132, n = 11, branch B2-cyc, step 1 (u-formulation): classify 7-point convex configurations
X = {p0..p6} whose distance 1 = diam(X) is attained exactly by the star pairs (i, i+3) mod 7 and whose
other 14 distances take at most 4 distinct values.  Exact: minimal associated primes over QQ
(Singular via Sage), points of 0-dimensional primes in QQbar (exact equality tests).

Parametrisation (derivation in the note, Section 6):
 walk w_k = p_{3k mod 7}; beta_k = alpha_{w_k} = angle at w_k between its D-neighbours; beta_k in (0,pi/3);
 sum beta_k = pi; closure sum_{k=0}^{6} prod_{l=1}^{k} (-e^{-i beta_l}) = 0.
 u_k = e^{i beta_k} (unit complex).  On the torus 1/u = conj(u), so the real closure equation and its
 conjugate give two polynomial equations; prod u_k = -1 encodes sum beta = pi (given the ranges).
 Sides (7):     S_k = 2 - u_k - 1/u_k                                (= |p_{w_k+3} p_{w_k+4}|^2)
 Diagonals (7): T_k = f(u_k,u_{k+1}), f(a,b) = 3 - a - 1/a - b - 1/b + ab + 1/(ab)   (= |p_{w_k+4} p_{w_k+6}|^2)
One variable u_j per block j of the angle partition (set partition of the 7 walk positions).

Search (complete, see the note): for every set partition P of the walk positions into <= 4 blocks, up to
the dihedral group on walk positions, take the minimal primes of I_P = <prod u + 1, closure(1/u)*mono,
closure(u)>.  Drop primes containing u_a - u_b (point lies in a coarser partition, processed separately)
or a polynomial that never vanishes at a valid point (u_j - 1, u_j + 1, u_j^2 - u_j + 1, u_a u_b - 1).
For a prime Q:
 - dim 0: all points in QQbar; keep |u_j| = 1, Im u_j > 0, Re u_j > 1/2; count distinct values of the 14
   squared distances exactly.
 - dim > 0: formal functions (k side functions, one diagonal function per block pair on a walk edge)
   modulo Q; if <= 4 classes remain -> FAMILY (reported, would need separate treatment); otherwise take all
   k side classes plus 5-k other classes: at a point with <= 4 values two of these coincide, and a
   side-side coincidence means u_a = u_b (u_a u_b = 1 is impossible at valid points), a coarser partition;
   so branch on Q + <numerator(F_a - F_b)> for every non-side-side pair (dimension drops strictly).
"""
import sys, time, itertools, json
from sage.all import PolynomialRing, QQ, AA, QQbar, ComplexField, I as II

T0 = time.time()
OUT = sys.argv[1] if (len(sys.argv) > 1 and not sys.argv[1].startswith('--')) else 'step1u_out.txt'
LOG = None
CHECK_ALL = '--all' in sys.argv
THRESH = 4  # max number of distinct values among the 14 non-D distances (4 = the real problem)
for _a in sys.argv:
    if _a.startswith('--thresh='):
        THRESH = int(_a[9:])
ONLY = None
for a in sys.argv:
    if a.startswith('--only='):
        ONLY = tuple(int(x) for x in a[7:].split(','))


def log(*a):
    global LOG
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    if LOG is None:
        LOG = open(OUT, 'w')
    LOG.write(s + '\n'); LOG.flush()


def rgs_partitions(n=7, maxb=4):
    res = []

    def rec(prefix, m):
        if len(prefix) == n:
            res.append(tuple(prefix)); return
        for b in range(min(m + 1, maxb)):
            rec(prefix + [b], max(m, b + 1))
    rec([0], 1)
    return res


def normalize(lab):
    mp = {}; out = []
    for x in lab:
        if x not in mp:
            mp[x] = len(mp)
        out.append(mp[x])
    return tuple(out)


def images(lab):
    for a in (1, 6):
        for b in range(7):
            new = [None] * 7
            for k in range(7):
                new[(a * k + b) % 7] = lab[k]
            yield normalize(new)


def canon(lab):
    return min(images(lab))


class Case:
    def __init__(self, lab):
        self.lab = lab
        self.k = max(lab) + 1
        k = self.k
        self.R = PolynomialRing(QQ, k, ['u%d' % j for j in range(k)], order='degrevlex')
        R = self.R
        self.Fr = R.fraction_field()
        u = self.u = R.gens()
        b = [u[lab[kk]] for kk in range(7)]
        E1 = R.prod(b) + 1
        E3 = sum((-1) ** kk * R.prod(b[1:kk + 1]) for kk in range(7))          # closure with u (conjugate eq.)
        E2 = sum((-1) ** kk * R.prod(b[kk + 1:7]) for kk in range(7))          # closure with 1/u, times b1..b6
        self.I0 = R.ideal([E1, E2, E3])
        self.E1, self.E2, self.E3 = E1, E2, E3
        Fr = self.Fr
        U = [Fr(x) for x in u]
        self.sides = [2 - U[j] - 1 / U[j] for j in range(k)]
        self.pairs = sorted({tuple(sorted((lab[kk], lab[(kk + 1) % 7]))) for kk in range(7)})
        self.diags = [self.fd(U[a], U[bb]) for (a, bb) in self.pairs]
        self.coarse = [u[a] - u[bb] for a, bb in itertools.combinations(range(k), 2)]
        self.never = ([u[j] - 1 for j in range(k)] + [u[j] + 1 for j in range(k)] +
                      [u[j] ** 2 - u[j] + 1 for j in range(k)] +
                      [u[a] * u[bb] - 1 for a, bb in itertools.combinations_with_replacement(range(k), 2)])

    @staticmethod
    def fd(a, b):
        return 3 - a - 1 / a - b - 1 / b + a * b + 1 / (a * b)

    def num(self, F):
        return self.R(F.numerator())


STATS = dict(primes=0, zero_dim=0, pts=0, torus_pts=0, valid_pts=0, families=0, branches=0,
             dropped_coarse=0, dropped_never=0)
FOUND = []
FAMILIES = []


def key_of(Q):
    return (str(Q.ring().gens()), tuple(str(g) for g in Q.groebner_basis()))


def primes_of(case, J):
    out = []
    for Q in J.minimal_associated_primes():
        if any(Q.reduce(p) == 0 for p in case.coarse):
            STATS['dropped_coarse'] += 1
            continue
        if any(Q.reduce(p) == 0 for p in case.never):
            STATS['dropped_never'] += 1
            continue
        out.append(Q)
    return out


def process(case, Q, depth, seen, path):
    kq = key_of(Q)
    if kq in seen:
        return
    seen.add(kq)
    STATS['primes'] += 1
    d = Q.dimension()
    if d == 0:
        STATS['zero_dim'] += 1
        handle_points(case, Q, path)
        return
    funcs = [('S%d' % j, f) for j, f in enumerate(case.sides)] + \
            [('T%d%d' % p, f) for p, f in zip(case.pairs, case.diags)]
    classes = []
    for nm, f in funcs:
        if not any(Q.reduce(case.num(f - g)) == 0 for _, g in classes):
            classes.append((nm, f))
    log('  ' * depth + f'prime dim={d} classes={[c[0] for c in classes]} path={path}')
    if len(classes) <= 4:
        STATS['families'] += 1
        FAMILIES.append((case.lab, path, [str(g) for g in Q.gens()]))
        log('  ' * depth + f'!!! FAMILY with <= 4 formal values: lab={case.lab} path={path} gens={Q.gens()}')
        return
    k = case.k
    chosen = classes[:k] + classes[k:][:5 - k]
    assert len(chosen) == 5 and all(c[0].startswith('S') for c in chosen[:k])
    for (na, fa), (nb, fb) in itertools.combinations(chosen, 2):
        if na.startswith('S') and nb.startswith('S'):
            continue
        STATS['branches'] += 1
        J = Q + case.R.ideal([case.num(fa - fb)])
        for Q2 in primes_of(case, J):
            process(case, Q2, depth + 1, seen, path + [f'{na}={nb}'])


def handle_points(case, Q, path):
    k = case.k
    pts = Q.variety(QQbar)
    for pt in pts:
        STATS['pts'] += 1
        uv = [pt[case.u[j]] for j in range(k)]
        if not all(x * x.conjugate() == 1 for x in uv):
            continue
        STATS['torus_pts'] += 1
        if not all(x.imag() > 0 and x.real() > QQbar(1) / 2 for x in uv):
            continue
        STATS['valid_pts'] += 1
        lab = case.lab
        U = [uv[lab[kk]] for kk in range(7)]
        S = [2 - U[kk] - U[kk].conjugate() for kk in range(7)]
        T = [Case.fd(U[kk], U[(kk + 1) % 7]) for kk in range(7)]
        vals = []
        for v in S + T:
            assert v.imag() == 0
            v = AA(v.real())
            if not any(v == w for w in vals):
                vals.append(v)
        nv = len(vals)
        rec = dict(lab=lab, path=path, u=[str(x) for x in uv], beta_over_pi=[float(ComplexField(80)(x).arg() / 3.141592653589793) for x in uv],
                   nvals=nv, vals=sorted(float(v) for v in vals),
                   u_minpolys=[str(x.minpoly()) for x in uv])
        log(f'    point lab={lab} path={path} beta/pi={rec["beta_over_pi"]} distinct14={nv}')
        if nv <= THRESH:
            ok, info = verify_geometry(case, uv)
            rec['geom_ok'] = ok; rec['geom'] = info
            log(f'    *** <=THRESH VALUES: lab={lab} nvals={nv} vals={rec["vals"]} geom_ok={ok} {info}')
            FOUND.append(rec)


def verify_geometry(case, uv):
    lab = case.lab
    W = [(3 * k) % 7 for k in range(7)]
    V = [QQbar(0)]
    z = QQbar(1)
    for kk in range(6):
        V.append(V[-1] + z)
        z = -z / uv[lab[kk + 1]]
    P = [None] * 7
    for kk in range(7):
        P[W[kk]] = V[kk]
    clos = (V[6] + z == 0)
    star = all((P[i] - P[(i + 3) % 7]).abs() == 1 for i in range(7))
    others = [AA((P[i] - P[j]).abs()) for i in range(7) for j in range(i + 1, 7) if (j - i) % 7 not in (3, 4)]
    less = all(x < 1 for x in others)
    allccw = all(AA(((P[j] - P[i]).conjugate() * (P[l] - P[i])).imag()) > 0
                 for i, j, l in itertools.combinations(range(7), 3))
    return (clos and star and less and allccw), dict(closure=clos, all_triples_ccw=allccw, star_unit=star,
                                                    others_lt_1=less)


def main():
    parts = rgs_partitions()
    reps = sorted({canon(p) for p in parts}, key=lambda t: (max(t), t))
    todo = parts if CHECK_ALL else reps
    if ONLY is not None:
        todo = [ONLY]
    MAXK = 4
    for a in sys.argv:
        if a.startswith('--maxk='):
            MAXK = int(a[7:])
    todo = [t for t in todo if max(t) + 1 <= MAXK]
    log(f'set partitions of 7 walk positions into <=4 blocks: {len(parts)}; dihedral classes: {len(reps)};'
        f' processing {len(todo)}')
    for lab in sorted(todo, key=lambda t: (max(t), t)):
        t1 = time.time()
        case = Case(lab)
        prs = primes_of(case, case.I0)
        log(f'[{lab}] k={case.k} pairs={case.pairs} primes kept={len(prs)} dims={[Q.dimension() for Q in prs]}')
        seen = set()
        for Q in prs:
            process(case, Q, 1, seen, [])
        log(f'   done {time.time() - t1:.1f}s  total {time.time() - T0:.0f}s  stats {STATS}')
    log('SUMMARY', STATS)
    log('FAMILIES', FAMILIES)
    log('FOUND (<=4 values):')
    for r in FOUND:
        log('  ', json.dumps(r))
    json.dump(dict(stats=STATS, found=FOUND, families=FAMILIES), open(OUT + '.json', 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
