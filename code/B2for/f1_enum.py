"""F1 enumeration: colourings of the 12 non-diameter pairs of the hexagon 0..5 (a1 a2 a3 b1 b2 b3),
diameters (0,3),(1,4),(2,5) = D.  Labels 1..4 (values < 1) by first occurrence, or 0 = D on 2-step
chords only (extra D-edges must pairwise meet, D-graph a forest, F4, <= 3 extras).
Filter: two-circle constraint (exact geometric fact, see common.py).  Output: D6 orbit representatives.
"""
import sys, json, time, itertools
from common import *

n = 6
P = pairs_of(n)
idx = {pq: k for k, pq in enumerate(P)}
DIAM = [idx[(i, i + 3)] for i in range(3)]
TWOSTEP = {idx[(min(i, (i + 2) % 6), max(i, (i + 2) % 6))] for i in range(6)}
free = [k for k in range(len(P)) if k not in DIAM]
cons = two_circle_constraints(n)
# enumeration order: greedy, pick next pair maximizing number of constraints completed
order = []
rem = list(free)
while rem:
    best = None
    for k in rem:
        S = set(order) | {k} | set(DIAM)
        c = sum(1 for t in cons if set(t) <= S and k in t)
        if best is None or c > best[0]:
            best = (c, k)
    order.append(best[1]); rem.remove(best[1])
pos = {k: i for i, k in enumerate(order)}
check_at = [[] for _ in order]
for t in cons:
    m = max((pos[k] for k in t if k in pos), default=-1)
    check_at[m].append(t)
G = dihedral(n)
col = [None] * len(P)
for k in DIAM:
    col[k] = 0
reps = []
nleaves = 0

def ok_cons(i):
    for (x, y, z, w) in check_at[i]:
        if col[x] == col[z] and col[y] == col[w]:
            return False
    return True

def rec(i, m):
    global nleaves
    if i == len(order):
        dp = [P[k] for k in range(len(P)) if col[k] == 0]
        if not dgraph_ok(n, dp):
            return
        nleaves += 1
        c = tuple(col)
        if canon(c, n, G, idx, order) == c:
            reps.append(c)
        return
    k = order[i]
    opts = list(range(1, min(m + 1, 4) + 1))
    if k in TWOSTEP:
        opts = [0] + opts
    for v in opts:
        col[k] = v
        if ok_cons(i):
            rec(i + 1, max(m, v))
    col[k] = None

t0 = time.time()
rec(0, 0)
print('order', order, 'pairs', [P[k] for k in order])
print('constraints', len(cons), 'leaves (after filters)', nleaves, 'orbit reps', len(reps), 'time %.1f' % (time.time() - t0))
json.dump({'n': 6, 'order': order, 'reps': reps}, open(sys.argv[1], 'w'))
