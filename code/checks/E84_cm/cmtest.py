"""Second implementation, realisability test (SageMath, separate from ../e84/decide.sing).

Necessary condition for a planar realisation of a colouring: the Cayley-Menger determinant of every
4 of its points vanishes (four points of the plane span no tetrahedron), the values are nonzero and
pairwise distinct.  Homogeneous in the values, so the LARGEST used colour index is set to 1 (any real
realisation can be scaled so); the conditions s != 0, s_a != s_b are imposed with one Rabinowitsch
variable t:  t * prod(s_a) * prod(s_a - s_b) - 1.  Pruned iff the reduced Groebner basis is [1].
The ring uses the variables in reverse order (t, s3, s2, s1, s0) and one Rabinowitsch variable, unlike the
first implementation (iterated saturation in Singular, Gram minors).
"""
import itertools
from sage.all import PolynomialRing, QQ, matrix

R = PolynomialRing(QQ, 't,s3,s2,s1,s0', order='degrevlex')
T = R.gen(0)
SV = {3: R.gen(1), 2: R.gen(2), 1: R.gen(3), 0: R.gen(4)}
D = PolynomialRing(QQ, 'x01,x02,x03,x12,x13,x23')
x01, x02, x03, x12, x13, x23 = D.gens()
CM = matrix(D, [[0, 1, 1, 1, 1], [1, 0, x01, x02, x03], [1, x01, 0, x12, x13],
                [1, x02, x12, 0, x23], [1, x03, x13, x23, 0]]).det()


def ideal_gens(c, n, pos):
    used = sorted(set(c))
    top = used[-1]
    val = {a: (R(1) if a == top else SV[a]) for a in used}
    F = set()
    for q in itertools.combinations(range(n), 4):
        a, b, e, f = q
        args = [val[c[pos[(a, b)]]], val[c[pos[(a, e)]]], val[c[pos[(a, f)]]],
                val[c[pos[(b, e)]]], val[c[pos[(b, f)]]], val[c[pos[(e, f)]]]]
        g = CM(*args)
        if g != 0:
            F.add(g)
    P = R(1)
    free = [a for a in used if a != top]
    for a in free:
        P *= val[a] * (val[a] - 1)
    for a, b in itertools.combinations(free, 2):
        P *= (val[a] - val[b])
    return list(F), P, used


def pruned(c, n, pos):
    F, P, used = ideal_gens(c, n, pos)
    if not F:
        return False, []
    G = R.ideal(F + [T * P - 1]).groebner_basis()
    return list(G) == [1], G
