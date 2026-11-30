"""Shared combinatorics for B2-for (Erdos #132, n=11).
Polygon with n (even) vertices 0..n-1 in convex cyclic order; diameters (i, i+n/2) have value D = 1.
Labels: 0 = D (squared distance 1), 1..4 = unknown squared values s1..s4 (< 1).
"""
import itertools

def pairs_of(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]

def cyc_dist(n, i, j):
    d = (j - i) % n
    return min(d, n - d)

def same_side(n, p, q, r, s):
    """r, s (distinct from p, q) on the same side of chord pq (convex position)."""
    def arc(x):
        return 0 < (x - p) % n < (q - p) % n
    return arc(r) == arc(s)

def two_circle_constraints(n):
    """(p,q,r,s): r,s on the same side of line pq => (|pr|,|qr|) != (|ps|,|qs|)."""
    P = pairs_of(n)
    idx = {pq: k for k, pq in enumerate(P)}
    def pi(a, b):
        return idx[(min(a, b), max(a, b))]
    cons = []
    for p, q in P:
        others = [x for x in range(n) if x not in (p, q)]
        for r, s in itertools.combinations(others, 2):
            if same_side(n, p, q, r, s):
                cons.append((pi(p, r), pi(q, r), pi(p, s), pi(q, s)))
    return cons

def dihedral(n):
    G = []
    for k in range(n):
        G.append(tuple((i + k) % n for i in range(n)))
        G.append(tuple((k - i) % n for i in range(n)))
    return G

def normalize(col, order):
    """Relabel values 1..4 by first occurrence along `order` (list of pair indices); 0 (=D) fixed."""
    mp = {0: 0}
    out = list(col)
    for k in order:
        v = col[k]
        if v not in mp:
            mp[v] = len(mp)
        out[k] = mp[v]
    return tuple(out)

def image(col, g, n, idx):
    P = pairs_of(n)
    out = [None] * len(P)
    for k, (p, q) in enumerate(P):
        a, b = g[p], g[q]
        out[idx[(min(a, b), max(a, b))]] = col[k]
    return out

def canon(col, n, G, idx, order):
    best = None
    for g in G:
        c = normalize(image(col, g, n, idx), order)
        if best is None or c < best:
            best = c
    return best

def dgraph_ok(n, dpairs, maxextra=3):
    """dpairs: list of D pairs (including diameters). Check: every two meet (share endpoint or cross),
    forest, F4 (middle neighbours of a vertex with >=3 D-neighbours have degree 1)."""
    def cross(e, f):
        (a, b), (c, d) = e, f
        if len({a, b, c, d}) < 4:
            return True
        def inside(x):
            return 0 < (x - a) % n < (b - a) % n
        return inside(c) != inside(d)
    for e, f in itertools.combinations(dpairs, 2):
        if not cross(e, f):
            return False
    # forest via union-find
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in dpairs:
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        par[ra] = rb
    deg = [0] * n
    nb = [[] for _ in range(n)]
    for a, b in dpairs:
        deg[a] += 1; deg[b] += 1
        nb[a].append(b); nb[b].append(a)
    for p in range(n):
        if len(nb[p]) >= 3:
            order = sorted(nb[p], key=lambda x: (x - p) % n)
            for q in order[1:-1]:
                if deg[q] != 1:
                    return False
    return True
