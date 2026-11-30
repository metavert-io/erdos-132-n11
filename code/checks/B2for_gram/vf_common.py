"""Helpers for the Gram-matrix re-check of the B2-for hexagon stage (independent of the B2for/ Groebner code).
Convention used to parse B2for/f1_reps.json (read from the json + common.py docstring):
  hexagon points 0..5 = a1 a2 a3 b1 b2 b3 in convex cyclic order; a col is a list of 15 labels
  over the pairs (i,j), i<j, in lexicographic order (0,1),(0,2),...,(4,5);
  label 0 = D (squared distance 1), labels 1..4 = unknown squared values s1..s4 (all distinct, != 1).
  Diameters (0,3),(1,4),(2,5) carry label 0.
"""
import itertools
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6)]
PIDX = {p: k for k, p in enumerate(PAIRS)}
def pidx(i, j):
    return PIDX[(min(i, j), max(i, j))]
DIAM = [pidx(0, 3), pidx(1, 4), pidx(2, 5)]
TWOSTEP = {pidx(i, (i + 2) % 6) for i in range(6)}
# the 12 symmetries of the hexagon preserving the diameter matching (rotations, reflections)
SYMS = [tuple((i + k) % 6 for i in range(6)) for k in range(6)] + \
       [tuple((k - i) % 6 for i in range(6)) for k in range(6)]

def relabel(col):
    mp = {0: 0}
    out = []
    for v in col:
        if v not in mp:
            mp[v] = len(mp)
        out.append(mp[v])
    return tuple(out)

def apply(col, g):
    out = [None] * 15
    for k, (p, q) in enumerate(PAIRS):
        out[pidx(g[p], g[q])] = col[k]
    return out

def mycanon(col):
    return min(relabel(apply(col, g)) for g in SYMS)

def valid(col):
    if len(col) != 15: return False
    if any(col[k] != 0 for k in DIAM): return False
    if any(v == 0 and k not in DIAM and k not in TWOSTEP for k, v in enumerate(col)): return False
    if any(not (0 <= v <= 4) for v in col): return False
    return True
