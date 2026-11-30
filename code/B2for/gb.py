"""Gröbner tools (Sage/Singular, exact over QQ).  Squared values: label 0 -> 1 (= D^2), label k -> s_k."""
import itertools, time
from sage.all import PolynomialRing, QQ, matrix

R = PolynomialRing(QQ, 's1,s2,s3,s4,t', order='degrevlex')
S = R.gens()[:4]
T = R.gens()[4]

def val(l):
    return R(1) if l == 0 else S[l - 1]

def cm4(d):
    """d = (d01,d02,d03,d12,d13,d23) squared distances of 4 points; planar iff det = 0."""
    d01, d02, d03, d12, d13, d23 = d
    M = matrix(R, [[0, 1, 1, 1, 1], [1, 0, d01, d02, d03], [1, d01, 0, d12, d13],
                   [1, d02, d12, 0, d23], [1, d03, d13, d23, 0]])
    return M.det()

def heron(x, y, z):
    return 2 * x * y + 2 * y * z + 2 * z * x - x * x - y * y - z * z

def cm_polys(n, col, idx):
    def v(a, b):
        return val(col[idx[(min(a, b), max(a, b))]])
    out = set()
    for q in itertools.combinations(range(n), 4):
        a, b, c, e = q
        f = cm4((v(a, b), v(a, c), v(a, e), v(b, c), v(b, e), v(c, e)))
        if f != 0:
            out.add(f)
    return list(out)

def sat_poly(nv):
    P = R(1)
    for i in range(nv):
        P *= S[i] * (1 - S[i])
        for j in range(i):
            P *= (S[i] - S[j])
    return P

def tri_polys(n, col, idx):
    def v(a, b):
        return val(col[idx[(min(a, b), max(a, b))]])
    out = set()
    for a, b, c in itertools.combinations(range(n), 3):
        out.add(heron(v(a, b), v(a, c), v(b, c)))
    return list(out)
