"""Erdos #132, n = 11, branch B2-cyc, step 2: all 11-point sets A = X + {x1..x4} with diam(A) = diam(X) = D,
no new pair at distance D (so G_D stays the 7-cycle of X), and at most 5 distinct distances in total.
Exact arithmetic in a field F closed under complex conjugation (here Q(zeta_7) via A_B1/cyclo.py).

Candidates for one new point x (complete): t = |D(X)| distinct distances in X, at most 5 - t new values.
Kn(x) = {p in X : |x-p|^2 in D(X)}.  (i) Kn(x) has 3 non-collinear points: x is the linear solve from
those three with squared distances in D(X)^3.  (ii) Otherwise Kn(x) lies on a line, so |Kn(x)| <= lam
(largest collinear subset of X; X strictly convex so lam = 2) and >= |X| - lam points of X lie at new
distances; with at most nn = 5 - t new values, if |X| - lam > nn then some new distance is shared by
>= ceil((|X|-lam)/nn) >= 3 points (checked), so x is the circumcentre of a triple of X.
"""
import sys, itertools, time, math
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'A_B1'))
from cyclo import CycloField


def sqd(F, p, q):
    return F.norm2(p - q)


def collinear(F, p, q, r):
    return F.is_real(F.mul(q - p, F.conj(r - p)))


def solve3(F, p, r):
    e1 = p[1] - p[0]
    e2 = p[2] - p[0]
    n = [F.norm2(pi) for pi in p]
    c1 = n[1] - n[0] - (r[1] - r[0])
    c2 = n[2] - n[0] - (r[2] - r[0])
    num = F.mul(c1, e2) - F.mul(c2, e1)
    den = F.mul(F.conj(e1), e2) - F.mul(F.conj(e2), e1)
    return F.div(F.el(num), F.el(den))


def profile(F, P):
    prof = {}
    for i, j in itertools.combinations(range(len(P)), 2):
        v = sqd(F, P[i], P[j])
        kk = F.key(v)
        if kk not in prof:
            prof[kk] = [v, 0]
        prof[kk][1] += 1
    return F.sorted_real(prof.values(), key=lambda t: t[0])  # certified order


def largest_collinear(F, S):
    lam = 2
    for i, j in itertools.combinations(range(len(S)), 2):
        lam = max(lam, sum(1 for t in range(len(S)) if t in (i, j) or collinear(F, S[i], S[j], S[t])))
    return lam


class Ext:
    def __init__(self, F, X, total=5, keep_diameter=True):
        self.keep = keep_diameter
        self.F = F
        self.X = X
        pr = profile(F, X)
        self.DX = [v for v, m in pr]
        self.DXkeys = {F.key(v) for v in self.DX}
        self.D2 = self.DX[-1]  # squared diameter (largest)
        self.Dkey = F.key(self.D2)
        self.t = len(self.DX)
        self.nn = total - self.t
        self.total = total
        self.lam = largest_collinear(F, X)
        need = len(X) - self.lam
        assert self.nn >= 1 and need > self.nn and math.ceil(need / self.nn) >= 3, (need, self.nn)

    def point_ok(self, x):
        """x may be added: distinct from X, all distances < D (strict: no new D pair, diameter kept),
        at most nn new squared values.  Returns frozenset of new keys and dict key->value, or None."""
        F = self.F
        new = {}
        for p in self.X:
            q = sqd(F, x, p)
            if q.is_zero():
                return None
            if self.keep and F.cmp_real(q, self.D2) >= 0:
                return None
            kq = F.key(q)
            if kq not in self.DXkeys:
                new[kq] = q
        if len(new) > self.nn:
            return None
        return new

    def candidates(self):
        F = self.F
        X = self.X
        raw = {}
        nsolve = 0; ntri = 0
        zero = F.const(0)
        for t in itertools.combinations(range(len(X)), 3):
            p = [X[i] for i in t]
            if collinear(F, *p):
                continue
            ntri += 1
            for r in itertools.product(self.DX, repeat=3):
                nsolve += 1
                x = solve3(F, p, list(r))
                if F.key(sqd(F, x, p[0])) == F.key(r[0]):
                    raw[F.key(x)] = x
            x = solve3(F, p, [zero, zero, zero])  # circumcentre
            raw[F.key(x)] = x
        good = []
        for kx, x in raw.items():
            new = self.point_ok(x)
            if new is not None:
                good.append((x, new))
        self.stats = dict(t=self.t, nn=self.nn, lam=self.lam, triples=ntri, solves=nsolve, raw=len(raw),
                          good=len(good))
        return good

    def extensions(self, m, good=None):
        """All m-subsets of candidates such that X + subset has <= total distances, all < D except X's D."""
        F = self.F
        if good is None:
            good = self.candidates()
        N = len(good)
        newk = [frozenset(nw.keys()) for x, nw in good]
        vals = {}
        for x, nw in good:
            vals.update(nw)
        pair = {}
        for i, j in itertools.combinations(range(N), 2):
            q = sqd(F, good[i][0], good[j][0])
            if self.keep and F.cmp_real(q, self.D2) >= 0:
                continue
            ks = set(newk[i]) | set(newk[j])
            kq = F.key(q)
            if kq not in self.DXkeys:
                ks.add(kq)
                vals[kq] = q
            if len(ks) > self.nn:
                continue
            pair[(i, j)] = frozenset(ks)
        out = []

        def rec(chosen, ks, start):
            if len(chosen) == m:
                out.append((list(chosen), ks))
                return
            for j in range(start, N):
                k2 = set(ks) | newk[j]
                ok = True
                for i in chosen:
                    pk = pair.get((i, j))
                    if pk is None:
                        ok = False; break
                    k2 |= pk
                    if len(k2) > self.nn:
                        ok = False; break
                if ok and len(k2) <= self.nn:
                    rec(chosen + [j], frozenset(k2), j + 1)

        rec([], frozenset(), 0)
        return [[good[i][0] for i in ch] for ch, ks in out], dict(compatible_pairs=len(pair), sets=len(out))


def regular7():
    F = CycloField(7)
    X = [F.zeta(k) for k in range(7)]
    return F, X


def main():
    t0 = time.time()
    F, X = regular7()
    E = Ext(F, X)
    good = E.candidates()
    print('X = R7 (unit circumradius, vertices zeta_7^k) in Q(zeta_7); D(X) multiplicities',
          [m for v, m in profile(F, X)], 'stats', E.stats, flush=True)
    # positive control: centre
    zero = F.const(0)
    cen = [g for g in good if g[0].is_zero()]
    print('positive control: centre is a candidate:', len(cen) == 1,
          'new values at centre:', [str(v) for v in cen[0][1].values()] if cen else None, flush=True)
    for x, nw in good:
        print('  candidate', F.key(x), 'approx', complex(F.num(x).real.mid(), F.num(x).imag.mid()) if False else
              (float(F.num(x).real.mid()), float(F.num(x).imag.mid())), 'new', len(nw), flush=True)
    res = {}
    for m in (1, 2, 3, 4):
        sets, st = E.extensions(m, good)
        vecs = {}
        nce = 0
        for ext in sets:
            A = X + ext
            pr = profile(F, A)
            mm = tuple(mu for v, mu in pr)
            assert len(pr) <= 5
            vecs[mm] = vecs.get(mm, 0) + 1
            if len(A) == 11:
                rare = sum(1 for mu in mm if mu <= 11)
                if rare < 2:
                    nce += 1
                    print('COUNTEREXAMPLE', mm, [F.key(a) for a in A], flush=True)
        res[m] = (len(sets), vecs)
        print(f'm={m}: {len(sets)} extension sets (|A|={7 + m}) {st}; multiplicity vectors (increasing distance): {vecs}'
              + (f'; counterexamples: {nce}' if m == 4 else ''), flush=True)
    # positive control: R7 + centre as a one-point extension with exactly one new distance
    one = E.extensions(1, good)[0]
    pc = [ext for ext in one if ext[0].is_zero()]
    if pc:
        pr = profile(F, X + pc[0])
        print('positive control R7+centre found as 1-point extension; distances', len(pr),
              'mult', [mu for v, mu in pr], flush=True)
    else:
        print('POSITIVE CONTROL FAILED', flush=True)
    print(f'time {time.time() - t0:.1f}s')


if __name__ == '__main__':
    main()
