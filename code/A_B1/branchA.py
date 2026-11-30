"""Branch A of Erdos #132 at n = 11, in exact arithmetic.

A hypothetical counterexample A (11 points, exactly 5 distances, diameter class <= 7 pairs, the
other four classes >= 12 pairs) that contains a 9-point 4-distance set S.  By Erdos-Fishburn (1996)
S is similar to one of four types; WLOG S equals one of the four explicit models below.  Write
A = S + {x, y}.  D(A) = D(S) + {delta} for one new squared distance delta.

Candidates for a new point x (exhaustive):
  (i)  Kn(x) = {s in S : |x-s|^2 in D(S)} contains three non-collinear points p0,p1,p2.  Then x is the
       unique point with |x-p_i|^2 = r_i for some (r0,r1,r2) in D(S)^3: a linear solve in K.
  (ii) otherwise Kn(x) lies on a line, so the >= 9 - lambda >= 3 points of S off Kn(x) (lambda = the
       largest collinear subset of S, checked <= 6 below) are all at the one new distance from x,
       hence x is the circumcentre of three points of S.
Every candidate lies in the cyclotomic field K, so every test below is an exact equality in K.
Then all pairs {x, y} with |D(S + {x, y})| <= 5 are listed, and each is tested as a counterexample.
"""
import sys, itertools, json, time
from fractions import Fraction
from cyclo import CycloField
from flint import fmpq_poly, fmpq


def lattice_model(F, pts):
    z6 = F.zeta(1)  # N = 6: zeta6 = e^{i pi/3}
    return [F.el(fmpq_poly([x]) + fmpq_poly([y]) * z6) for (x, y) in pts]


def make_models():
    models = {}
    F9 = CycloField(9)
    models["R9"] = (F9, [F9.zeta(k) for k in range(9)])
    F6 = CycloField(6)
    H = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    T1 = H + [(1, 1), (-1, 2)]
    T2 = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 2), (1, 1), (2, 0), (1, -1), (0, -1)]
    models["T1"] = (F6, lattice_model(F6, T1))
    models["T2"] = (F6, lattice_model(F6, T2))
    F12 = CycloField(12)
    s3 = F12.el(F12.zeta(1) + F12.zeta(11))  # sqrt(3)
    om = F12.zeta(4)  # e^{2 pi i/3}
    radii = [F12.const(1), F12.el(F12.const(1) + s3), F12.el(-(F12.const(2) + s3))]
    Cpts = []
    for a in radii:
        for j in range(3):
            Cpts.append(F12.mul(a, F12.el(om ** j)))
    models["C"] = (F12, Cpts)
    return models


def sqd(F, p, q):
    d = p - q
    return F.norm2(d)


def distance_profile(F, P):
    prof = {}
    for i, j in itertools.combinations(range(len(P)), 2):
        k = F.key(sqd(F, P[i], P[j]))
        prof.setdefault(k, [sqd(F, P[i], P[j]), 0])
        prof[k][1] += 1
    # sort by numerical value
    items = F.sorted_real(prof.values(), key=lambda t: t[0])  # certified order
    return items  # list of [value, multiplicity] in increasing order


def collinear(F, p, q, r):
    w = F.mul(q - p, F.conj(r - p))
    return F.is_real(w)


def solve3(F, p, r):
    """x with |x-p_i|^2 - |x-p_0|^2 = r_i - r_0 (i=1,2); r may be None for circumcentre."""
    e1 = p[1] - p[0]
    e2 = p[2] - p[0]
    n = [F.norm2(pi) for pi in p]
    c1 = n[1] - n[0] - (r[1] - r[0])
    c2 = n[2] - n[0] - (r[2] - r[0])
    # x*conj(e_i) + conj(x)*e_i = c_i
    num = F.mul(c1, e2) - F.mul(c2, e1)
    den = F.mul(F.conj(e1), e2) - F.mul(F.conj(e2), e1)
    return F.div(F.el(num), F.el(den))


def run_model(name, F, S, log):
    t0 = time.time()
    assert len({F.key(s) for s in S}) == 9
    prof = distance_profile(F, S)
    DS = [v for v, m in prof]
    DSkeys = {F.key(v) for v in DS}
    log(f"[{name}] field Q(zeta_{F.N}); |S| = 9; squared-distance profile (increasing): "
        + ", ".join(f"{float(F.real_num(v).mid()):.6f}:{m}" for v, m in prof))
    assert len(DS) == 4, "model is not a 4-distance set"
    # collinearity data
    lam = 2
    for i, j, k in itertools.combinations(range(9), 3):
        if collinear(F, S[i], S[j], S[k]):
            line = [t for t in range(9) if collinear(F, S[i], S[j], S[t])]
            lam = max(lam, len(line))
    log(f"[{name}] largest collinear subset of S: {lam} (need <= 6 for case (ii))")
    assert lam <= 6
    triples = [t for t in itertools.combinations(range(9), 3)
               if not collinear(F, S[t[0]], S[t[1]], S[t[2]])]
    cands = {}
    nsolve = 0
    for t in triples:
        p = [S[i] for i in t]
        for r in itertools.product(DS, repeat=3):
            nsolve += 1
            x = solve3(F, p, list(r))
            if F.key(sqd(F, x, p[0])) != F.key(r[0]):
                continue
            cands[F.key(x)] = x
        zero = F.const(0)
        x = solve3(F, p, [zero, zero, zero])  # circumcentre
        cands[F.key(x)] = x
    log(f"[{name}] {len(triples)} non-collinear triples, {nsolve} linear solves, "
        f"{len(cands)} distinct raw candidates")
    # single-point filter
    Skeys = {F.key(s) for s in S}
    good = []
    for kx, x in cands.items():
        if kx in Skeys:
            continue
        new = {}
        for s in S:
            q = sqd(F, x, s)
            kq = F.key(q)
            if kq not in DSkeys:
                new[kq] = q
        if len(new) <= 1:
            delta = next(iter(new.values())) if new else None
            good.append((x, delta))
    log(f"[{name}] candidates with at most one new distance to S: {len(good)} "
        f"({sum(1 for g in good if g[1] is None)} with none)")
    # pair stage
    found = []
    for (x, dx), (y, dy) in itertools.combinations(good, 2):
        new = {}
        if dx is not None:
            new[F.key(dx)] = dx
        if dy is not None:
            new[F.key(dy)] = dy
        if len(new) > 1:
            continue
        q = sqd(F, x, y)
        kq = F.key(q)
        if kq not in DSkeys:
            new[kq] = q
        if len(new) > 1:
            continue
        A = S + [x, y]
        found.append(A)
    log(f"[{name}] pairs {{x,y}} giving an 11-point set with <= 5 distances: {len(found)}")
    results = []
    for A in found:
        pr = distance_profile(F, A)
        mults = [m for v, m in pr]
        rare = sum(1 for m in mults if m <= 11)
        results.append((A, pr, mults, rare))
    for A, pr, mults, rare in results:
        assert len(pr) == 5, f"11-point set with {len(pr)} distances found: contradicts g(4)=9"
    nce = sum(1 for r in results if r[3] < 2)
    prof_set = {}
    for A, pr, mults, rare in results:
        prof_set.setdefault(tuple(mults), 0)
        prof_set[tuple(mults)] += 1
    log(f"[{name}] multiplicity vectors (increasing distance) of the sets found: "
        + "; ".join(f"{k} x{v}" for k, v in sorted(prof_set.items())))
    log(f"[{name}] counterexamples (fewer than two distances with multiplicity <= 11): {nce}")
    log(f"[{name}] time {time.time()-t0:.1f}s")
    return results, nce


def main():
    out = []

    def log(s):
        print(s, flush=True)
        out.append(s)

    models = make_models()
    total_ce = 0
    allres = {}
    for name in ["T1", "T2", "C", "R9"]:
        F, S = models[name]
        res, nce = run_model(name, F, S, log)
        total_ce += nce
        allres[name] = (F, res)
    log(f"TOTAL counterexamples in Branch A: {total_ce}")
    return allres


if __name__ == "__main__":
    main()
