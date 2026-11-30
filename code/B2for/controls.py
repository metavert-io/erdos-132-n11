"""Positive-control colourings (combinatorial: chord value of a regular N-gon depends only on the step)."""
import itertools
from common import *

def octagon_colouring(N, pts):
    """pts: 8 vertex indices of the regular N-gon in cyclic order, (pts[i], pts[i+4]) must be diameters
    (largest step).  Returns octagon colouring (labels by first occurrence; 0 = D) or None."""
    n = 8
    P = pairs_of(n)
    maxstep = N // 2
    def step(a, b):
        d = abs(a - b) % N
        return min(d, N - d)
    for i in range(4):
        if step(pts[i], pts[i + 4]) != maxstep:
            return None
    col = []
    mp = {maxstep: 0}
    for (i, j) in P:
        s = step(pts[i], pts[j])
        if s not in mp:
            mp[s] = len(mp)
        col.append(mp[s])
    return tuple(col)

def hexagon_colouring(N, pts):
    n = 6
    P = pairs_of(n)
    maxstep = N // 2
    def step(a, b):
        d = abs(a - b) % N
        return min(d, N - d)
    for i in range(3):
        if step(pts[i], pts[i + 3]) != maxstep:
            return None
    mp = {maxstep: 0}; col = []
    for (i, j) in P:
        s = step(pts[i], pts[j])
        if s not in mp:
            mp[s] = len(mp)
        col.append(mp[s])
    return tuple(col)

def controls():
    out = {}
    out['R8'] = [octagon_colouring(8, list(range(8)))]
    out['R10-2'] = [octagon_colouring(10, [1, 2, 3, 4, 6, 7, 8, 9])]
    r11 = []
    for S in itertools.combinations(range(11), 8):
        c = octagon_colouring(11, list(S))
        if c is not None:
            r11.append((S, c))
    out['R11-3'] = r11
    return out

if __name__ == '__main__':
    c = controls()
    print('R8', c['R8']); print('R10-2', c['R10-2'])
    print('R11-3 count', len(c['R11-3']))
    for S, col in c['R11-3'][:20]:
        print(S, col)
