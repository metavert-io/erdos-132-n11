"""Second implementation, shared part: colourings of K_n and brute-force canonical forms.

Written separately from ../e84/col.py.  Pairs are ordered by their larger point first, then the
smaller one, i.e. (0,1),(0,2),(1,2),(0,3),... (the same colex order, so that a point added last
appends its pairs), and a colouring is a tuple of colours 0..3.  The canonical form is the
lexicographically smallest image over the WHOLE group S_n x S_4 (no invariants, no pruning), returned
as a tuple of digits.
"""
import itertools
import numpy as np

PERM4 = np.array(list(itertools.permutations(range(4))), dtype=np.int8)


def pair_list(n):
    out = []
    for b in range(1, n):
        for a in range(b):
            out.append((a, b))
    return out


def pair_pos(n):
    return {p: k for k, p in enumerate(pair_list(n))}


_T = {}


def table(n):
    """For every point permutation g (as a tuple, point i -> g[i]) the array A with
    image(c)[k] = c[A[k]]."""
    if n not in _T:
        pl = pair_list(n)
        pos = pair_pos(n)
        rows = []
        for g in itertools.permutations(range(n)):
            A = [0] * len(pl)
            for k, (a, b) in enumerate(pl):
                x, y = g[a], g[b]
                A[pos[(min(x, y), max(x, y))]] = k
            rows.append(A)
        _T[n] = np.array(rows, dtype=np.int16)
    return _T[n]


def lexmin_rows(M):
    """Lexicographically smallest row of a 2-D integer array (column by column elimination)."""
    idx = np.arange(M.shape[0])
    for k in range(M.shape[1]):
        col = M[idx, k]
        idx = idx[col == col.min()]
        if len(idx) == 1:
            break
    return tuple(int(v) for v in M[idx[0]])


def canon(c, n, colours=True):
    """Smallest image of c under S_n x S_4 (colours=True) or under S_n alone (colours=False)."""
    A = table(n)
    c = np.asarray(c, dtype=np.int8)
    best = None
    for p in (PERM4 if colours else PERM4[:1]):
        imgs = p[c][A]
        r = lexmin_rows(imgs)
        if best is None or r < best:
            best = r
    return best


def all_images(c, n):
    """Set of all images of c under S_n x S_4, as digit tuples."""
    A = table(n)
    c = np.asarray(c, dtype=np.int8)
    out = set()
    for p in PERM4:
        imgs = p[c][A]
        out.update(map(tuple, imgs.tolist()))
    return out


def restrict(c, n, keep):
    """Colouring induced on the sorted point list keep, relabelled 0..len(keep)-1."""
    pos = pair_pos(n)
    keep = sorted(keep)
    return tuple(c[pos[(keep[a], keep[b])]] for (a, b) in pair_list(len(keep)))


def burnside_count(n):
    """Orbits of S_n x S_4 on 4-colourings of the pairs (cycle index, written from scratch)."""
    from math import factorial
    from fractions import Fraction
    total = Fraction(0)
    pl = pair_list(n)
    pos = pair_pos(n)
    for g in itertools.permutations(range(n)):
        img = [pos[tuple(sorted((g[a], g[b])))] for (a, b) in pl]
        lens = []
        done = set()
        for k in range(len(pl)):
            if k in done:
                continue
            l, x = 0, k
            while x not in done:
                done.add(x)
                x = img[x]
                l += 1
            lens.append(l)
        for p in itertools.permutations(range(4)):
            prod = 1
            for l in lens:
                # colours a with p^l(a) = a: a lies on a cycle of p whose length divides l
                fixed = 0
                for a in range(4):
                    b, cl = p[a], 1
                    while b != a:
                        b, cl = p[b], cl + 1
                    fixed += (l % cl == 0)
                prod *= fixed
            total += prod
    q = total / (factorial(n) * 24)
    assert q.denominator == 1
    return int(q)
