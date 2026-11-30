"""Branch B1 of Erdos #132 at n = 11: some class has vertex cover number exactly 3, so A minus that
cover is an 8-point 4-distance set S8.  By the computer classification in ../E84 (Theorem 4A.1 of the
note: every planar 8-point set with at most four distances is similar to one of the 39 bases below,
which form 15 similarity classes), S8 is similar to R8, R7+ (regular heptagon with centre), the unit
square with four outward equilateral apexes, or an 8-point subset of a 9-point 4-distance set
(Erdos-Fishburn types).  The same list is Shinohara 2008, Thm 1.2(a) (Discrete Math. 308), now only a
cross-check.  WLOG S8 is exactly one of the models below; we list all 3-point extensions of S8 that
keep at most 5 distances (exact arithmetic) and test each 11-point set as a counterexample.
"""
import itertools, time, sys
from flint import fmpq_poly
from cyclo import CycloField
import extend as EX
import branchA as BA
import checkA as CA


def e8_models():
    M = []
    F8 = CycloField(8)
    M.append(("R8", F8, [F8.zeta(k) for k in range(8)]))
    F7 = CycloField(7)
    M.append(("R7+", F7, [F7.zeta(k) for k in range(7)] + [F7.const(0)]))
    F12 = CycloField(12)
    z = F12.zeta
    one = F12.const(1)
    sq = [F12.const(0), one, F12.el(one + z(3)), z(3),
          z(10), F12.el(one + z(1)), F12.el(z(3) + z(2)), z(5)]
    M.append(("Sq4", F12, sq))
    nine = BA.make_models()
    for name in ["T1", "T2", "C", "R9"]:
        F, S = nine[name]
        for d in range(9):
            M.append((f"{name}-{d}", F, [S[i] for i in range(9) if i != d]))
    return M


def main():
    t0 = time.time()
    tot_sets = 0
    tot_ce = 0
    vecs = {}
    for name, F, S in e8_models():
        pr = EX.profile(F, S)
        DS = [v for v, m in pr]
        assert len(S) == 8 and len(DS) == 4, (name, len(DS))
        sets, st = EX.extensions(F, S, DS, 3)
        line = (f"[{name}] Q(zeta_{F.N}) mult(incr) {tuple(m for v, m in pr)} lambda={st['lam']} "
                f"solves={st['solves']} raw={st['raw']} good={st['good']} pairs={st['compatible_pairs']} "
                f"11-sets={st['extensions']}")
        res = []
        for A in sets:
            p = EX.profile(F, A)
            mm = tuple(m for v, m in p)
            assert len(p) == 5, f"{name}: 11-point set with {len(p)} distances"
            rare = sum(1 for m in mm if m <= 11)
            if rare < 2:
                tot_ce += 1
                print("COUNTEREXAMPLE", name, mm, [F.key(a) for a in A], flush=True)
            ident = ""
            if F.N == 6:
                hit = [wn for wn, WP in CA.W.items() if CA.similar(F, A, WP)]
                ident = hit[0] if len(hit) == 1 else f"?{hit}"
            res.append((mm, ident))
            vecs.setdefault((mm, ident), 0)
            vecs[(mm, ident)] += 1
        tot_sets += len(sets)
        summ = {}
        for r in res:
            summ[r] = summ.get(r, 0) + 1
        print(line + ("  " + "; ".join(f"{k[0]}{(' ' + k[1]) if k[1] else ''} x{v}" for k, v in summ.items()) if summ else ""), flush=True)
    print(f"TOTAL 11-point <=5-distance sets found from E8(4) bases: {tot_sets}; "
          f"by (vector, class): {vecs}")
    print(f"TOTAL counterexamples in Branch B1: {tot_ce}; time {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
