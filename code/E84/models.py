"""Explicit planar point sets in exact arithmetic (SageMath cyclotomic fields), written independently
of the python-flint code of Branches A and B1.

dist_labels(P) returns the squared-distance matrix as integer labels (equal label = equal squared
distance, decided exactly) and the list of distinct values sorted increasingly (certified through
QQbar), so subsets can be coloured by table look-up.
"""
import itertools
from sage.all import CyclotomicField, QQbar, AA


def regular(N, centre=False):
    K = CyclotomicField(N)
    z = K.gen()
    P = [z ** k for k in range(N)]
    if centre:
        P.append(K(0))
    return K, P


def lattice6(pts):
    K = CyclotomicField(6)
    w = K.gen()
    return K, [K(x) + K(y) * w for (x, y) in pts]


def square_apexes():
    K = CyclotomicField(12)
    z = K.gen()
    return K, [K(0), K(1), 1 + z ** 3, z ** 3, z ** 10, 1 + z, z ** 3 + z ** 2, z ** 5]


def model_C():
    K = CyclotomicField(12)
    z = K.gen()
    s3 = z + z ** 11
    om = z ** 4
    return K, [a * om ** j for a in (K(1), 1 + s3, -(2 + s3)) for j in range(3)]


H7 = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
T1PTS = H7 + [(1, 1), (-1, 2)]
T2PTS = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 2), (1, 1), (2, 0), (1, -1), (0, -1)]
# Wei's three 11-point lattice sets (coordinates as in checkA.py of Branch A, from Marchetto's note)
WPTS = {
    'W1': [(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 0), (2, 1), (3, -1)],
    'W2': [(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 0), (3, -1), (3, 0)],
    'W3': [(0, 0), (0, 1), (0, 2), (1, -1), (1, 0), (1, 1), (1, 2), (2, -1), (2, 1), (3, -1), (3, 0)],
}


def nine_point_models():
    K6, T1 = lattice6(T1PTS)
    _, T2 = lattice6(T2PTS)
    K12, C = model_C()
    K9, R9 = regular(9)
    return {'T1': (K6, T1), 'T2': (K6, T2), 'C': (K12, C), 'R9': (K9, R9)}


def bases39():
    """The 39 eight-point bases of Branch B1: R8, R7+, Sq4 and the 36 one-point deletions."""
    out = []
    out.append(('R8',) + regular(8))
    out.append(('R7+',) + regular(7, centre=True))
    out.append(('Sq4',) + square_apexes())
    for name, (K, S) in nine_point_models().items():
        for d in range(9):
            out.append(('%s-%d' % (name, d), K, [S[i] for i in range(9) if i != d]))
    return out


def sqd(a, b):
    d = a - b
    return d * d.conjugate()


def dist_labels(P):
    n = len(P)
    vals = []
    lab = [[None] * n for _ in range(n)]
    for i, j in itertools.combinations(range(n), 2):
        v = sqd(P[i], P[j])
        assert v != 0, 'repeated point'
        for k, w in enumerate(vals):
            if w == v:
                lab[i][j] = lab[j][i] = k
                break
        else:
            vals.append(v)
            lab[i][j] = lab[j][i] = len(vals) - 1
    # sort the distinct values increasingly (exact comparison in AA)
    av = [AA(QQbar(v)) for v in vals]
    order = sorted(range(len(vals)), key=lambda k: av[k])
    rank = {k: r for r, k in enumerate(order)}
    lab = [[None if x is None else rank[x] for x in row] for row in lab]
    return lab, [av[k] for k in order]
