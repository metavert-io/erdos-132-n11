"""Cross-checks for Branch A against Wei's three lattice sets (coordinates from Marchetto's note).

1. Profiles of W1, W2, W3.
2. Every 9-point subset of each W_i with exactly 4 distances, and its type (T1/T2/C/R9 by
   multiplicity vector).
3. Every 11-point set found by branchA.py is identified up to similarity with one of W1, W2, W3.
"""
import itertools
from cyclo import CycloField
from flint import fmpq_poly
import branchA as BA

F6 = CycloField(6)
z6 = F6.zeta(1)


def L(pts):
    return [F6.el(fmpq_poly([a]) + fmpq_poly([b]) * z6) for a, b in pts]


W = {
    "W1": L([(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 0), (2, 1), (3, -1)]),
    "W2": L([(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 0), (3, -1), (3, 0)]),
    "W3": L([(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 1), (3, -1), (3, 0)]),
}


def mults(F, P):
    return tuple(m for v, m in BA.distance_profile(F, P))


def similar(F, A, B):
    """Is there a similarity z -> a z + b or a conj(z) + b of the plane mapping set A onto set B?"""
    if len(A) != len(B):
        return False
    Bkeys = {F.key(b) for b in B}
    a0, a1 = A[0], A[1]
    d = a1 - a0
    for w0, w1 in itertools.permutations(B, 2):
        for refl in (False, True):
            if refl:
                aa0, dd = F.conj(a0), F.conj(d)
                img = [F.conj(z) for z in A]
            else:
                aa0, dd = a0, d
                img = A
            alpha = F.div(w1 - w0, dd)
            beta = w0 - F.mul(alpha, aa0)
            ok = True
            for z in img:
                if F.key(F.el(F.mul(alpha, z) + beta)) not in Bkeys:
                    ok = False
                    break
            if ok:
                return True
    return False


def main():
    types = {(16, 9, 7, 4): "T1", (15, 9, 6, 6): "T2", (6, 18, 6, 6): "C", (9, 9, 9, 9): "R9"}
    for name, P in W.items():
        m = mults(F6, P)
        sub4 = []
        for drop in itertools.combinations(range(11), 2):
            S = [P[i] for i in range(11) if i not in drop]
            mm = mults(F6, S)
            if len(mm) == 4:
                sub4.append((drop, types.get(mm, f"??{mm}")))
        print(f"{name}: multiplicities by increasing distance {m}; 9-point 4-distance subsets: "
              f"{len(sub4)} {[t for d, t in sub4]}")
    models = BA.make_models()
    for name in ["T1", "T2"]:
        F, S = models[name]
        res, nce = BA.run_model(name, F, S, lambda s: None)
        ids = []
        for A, pr, mm, rare in res:
            hit = [wn for wn, WP in W.items() if similar(F, A, WP)]
            ids.append(hit[0] if len(hit) == 1 else f"?{hit}")
        print(f"sets from {name}: similarity classes {ids}")


if __name__ == "__main__":
    main()
