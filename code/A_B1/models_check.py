"""Identify the explicit models with the classes of the two classification theorems used.

1. Erdos-Fishburn (1996), Theorem 1: a 9-point set with exactly four distances is similar to R9 or to
   one of three further configurations (four similarity classes in all).  The four models of
   branchA.py are 9-point 4-distance sets with pairwise different multiplicity vectors, so they are
   pairwise non-similar, and therefore represent the four classes one-to-one (whatever the figure
   in the paper looks like).

2. Cross-check only (Branch B1 now rests on the computer classification in ../E84, which shows
   directly that every 8-point set with at most four distances is similar to one of the 39 bases):
   Shinohara (2008), Theorem 1.2(a): an 8-point 4-distance set is similar to R8, R7+, the
   configuration of his Fig. 1(e), or an 8-point subset of a 9-point 4-distance set.  The model Sq4
   (unit square with an equilateral triangle erected outward on each side) is an 8-point 4-distance
   set whose multiplicity vector differs from those of R8, R7+ and of all 36 one-point deletions of
   the four 9-point models.  So Sq4 is similar to none of those, hence (by the theorem) to Fig. 1(e),
   and the 39 bases of branchB1.py meet every class of Shinohara's list.

Multiplicity vectors are listed by increasing distance (a similarity invariant; the order is certified,
and the multisets alone already separate the classes).
"""
import extend as EX
import branchA as BA
import branchB1 as B1


def main():
    nine = BA.make_models()
    vec9 = {}
    for name in ["T1", "T2", "C", "R9"]:
        F, S = nine[name]
        pr = EX.profile(F, S)
        assert len(S) == 9 and len({F.key(s) for s in S}) == 9
        assert len(pr) == 4, (name, len(pr))
        vec9[name] = tuple(m for v, m in pr)
        print(f"9-point model {name}: 4 distances, multiplicities (increasing) {vec9[name]}")
    assert len(set(vec9.values())) == 4
    # the same holds for the multisets, so the conclusion does not depend on ordering the distances
    assert len({tuple(sorted(v)) for v in vec9.values()}) == 4
    print("the four 9-point models are pairwise non-similar: they represent the four Erdos-Fishburn classes")

    bases = B1.e8_models()
    assert len(bases) == 39
    vec8 = {}
    for name, F, S in bases:
        pr = EX.profile(F, S)
        assert len(S) == 8 and len({F.key(s) for s in S}) == 8
        assert len(pr) == 4, (name, len(pr))
        vec8[name] = tuple(m for v, m in pr)
    others = {v for k, v in vec8.items() if k != "Sq4"}
    print(f"Sq4 multiplicities (increasing) {vec8['Sq4']}; R8 {vec8['R8']}; R7+ {vec8['R7+']}")
    print(f"distinct vectors among R8, R7+ and the 36 deletions: {sorted(others)}")
    assert vec8["Sq4"] not in others
    assert tuple(sorted(vec8["Sq4"])) not in {tuple(sorted(v)) for v in others}
    print("Sq4 is similar to none of R8, R7+ or the 36 deletions, so it is Shinohara's Fig. 1(e) class")
    print("MODELS OK")


if __name__ == "__main__":
    main()
