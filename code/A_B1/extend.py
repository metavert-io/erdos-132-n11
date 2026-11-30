"""Generic exact extension search: all ways to add m points to a base set S (exact, in Q(zeta_N))
so that the result has at most |D(S)| + 1 distinct distances.

Candidate points (exhaustive, see branchA.py docstring): for a new point x with
Kn(x) = {s in S : |x-s|^2 in D(S)}, either Kn(x) contains a non-collinear triple (x is found by a
linear solve from three squared distances in D(S)), or Kn(x) lies on a line and then the
>= |S| - lambda >= 3 points of S off that line share the single new distance, so x is the
circumcentre of a triple of S.  lambda = largest collinear subset of S, required <= |S| - 3.
"""
import itertools
from cyclo import CycloField


def sqd(F, p, q):
    return F.norm2(p - q)


def profile(F, P):
    prof = {}
    for i, j in itertools.combinations(range(len(P)), 2):
        v = sqd(F, P[i], P[j])
        k = F.key(v)
        if k not in prof:
            prof[k] = [v, 0]
        prof[k][1] += 1
    return F.sorted_real(prof.values(), key=lambda t: t[0])  # certified order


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


def largest_collinear(F, S):
    lam = min(2, len(S))
    n = len(S)
    for i, j in itertools.combinations(range(n), 2):
        line = [t for t in range(n) if t in (i, j) or collinear(F, S[i], S[j], S[t])]
        lam = max(lam, len(line))
    return lam


def candidates(F, S, DS):
    """All points x not in S with at most one squared distance to S outside DS.
    Returns list of (x, delta or None, keys of distances)."""
    n = len(S)
    lam = largest_collinear(F, S)
    assert lam <= n - 3, (lam, n)
    DSkeys = {F.key(v) for v in DS}
    raw = {}
    zero = F.const(0)
    nsolve = 0
    ntri = 0
    for t in itertools.combinations(range(n), 3):
        p = [S[i] for i in t]
        if collinear(F, *p):
            continue
        ntri += 1
        for r in itertools.product(DS, repeat=3):
            nsolve += 1
            x = solve3(F, p, list(r))
            if F.key(sqd(F, x, p[0])) == F.key(r[0]):
                raw[F.key(x)] = x
        x = solve3(F, p, [zero, zero, zero])
        raw[F.key(x)] = x
    Skeys = {F.key(s) for s in S}
    good = []
    for kx, x in raw.items():
        if kx in Skeys:
            continue
        new = {}
        for s in S:
            q = sqd(F, x, s)
            kq = F.key(q)
            if kq not in DSkeys:
                new[kq] = q
        if len(new) <= 1:
            good.append((x, next(iter(new.values())) if new else None))
    stats = dict(lam=lam, triples=ntri, solves=nsolve, raw=len(raw), good=len(good))
    return good, stats


def extensions(F, S, DS, m):
    """All m-subsets of candidates whose union with S has <= |DS|+1 distances."""
    good, stats = candidates(F, S, DS)
    DSkeys = {F.key(v) for v in DS}
    N = len(good)
    # pair compatibility: returns the set of new keys (<=1) or None if incompatible
    newkey = [None if d is None else F.key(d) for (x, d) in good]
    pairnew = {}
    for i, j in itertools.combinations(range(N), 2):
        ks = set()
        if newkey[i] is not None:
            ks.add(newkey[i])
        if newkey[j] is not None:
            ks.add(newkey[j])
        if len(ks) > 1:
            continue
        q = sqd(F, good[i][0], good[j][0])
        kq = F.key(q)
        if kq not in DSkeys:
            ks.add(kq)
        if len(ks) > 1:
            continue
        pairnew[(i, j)] = ks
    stats["compatible_pairs"] = len(pairnew)
    out = []

    def rec(chosen, ks, start):
        if len(chosen) == m:
            out.append([good[i][0] for i in chosen])
            return
        for j in range(start, N):
            ok = True
            k2 = set(ks)
            for i in chosen:
                pk = pairnew.get((i, j))
                if pk is None:
                    ok = False
                    break
                k2 |= pk
                if len(k2) > 1:
                    ok = False
                    break
            if not ok:
                continue
            if newkey[j] is not None:
                k2.add(newkey[j])
                if len(k2) > 1:
                    continue
            rec(chosen + [j], k2, j + 1)

    rec([], set(), 0)
    stats["extensions"] = len(out)
    return [S + ext for ext in out], stats
