"""Independent re-enumeration of the hexagon colourings of Branch B2-for (plain Python, no shared code).

Hexagon vertices 0..5 in convex cyclic order; the long diagonals (0,3), (1,4), (2,5) have the
diameter value (label 0).  Every other pair gets label 0 (diameter; allowed only on the six 2-step
chords (i, i+2)) or a label 1..4 (one of at most four values below the diameter; equal labels mean
equal values, different labels different values).  Necessary conditions (proofs in the note):
  * the label-0 pairs pairwise meet (share a vertex or cross), form a forest, and every middle
    neighbour of a vertex with >= 3 label-0 neighbours has label-0 degree 1 (fact F4);
  * two-circle rule: if r, s lie on the same side of the chord pq, then (|pr|,|qr|) != (|ps|,|qs|).
Here a colouring is counted once per set partition of the non-diameter values (labels are
canonicalised by first occurrence in lexicographic pair order).  Output: the number of colourings,
the number of orbits under the 12 symmetries of the hexagon, and (if B2for/f1_reps.json is present)
whether the orbit set equals the one used by f1_gb.py.
"""
import itertools, json, os, sys

N = 6
PAIRS = [(i, j) for i in range(N) for j in range(i + 1, N)]
PI = {p: k for k, p in enumerate(PAIRS)}


def pid(a, b):
    return PI[(a, b) if a < b else (b, a)]


DIAG = {pid(i, i + 3) for i in range(3)}
TWO = {pid(i, (i + 2) % N) for i in range(N)}
FREE = [k for k in range(15) if k not in DIAG]


def between(a, b, x):
    """x strictly inside the arc from a to b (counterclockwise)."""
    return 0 < (x - a) % N < (b - a) % N


def crosses(e, f):
    (a, b), (c, d) = e, f
    if len({a, b, c, d}) < 4:
        return True  # they meet at a vertex
    return between(a, b, c) != between(a, b, d)


def d_ok(dpairs):
    for e, f in itertools.combinations(dpairs, 2):
        if not crosses(e, f):
            return False
    parent = list(range(N))

    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for a, b in dpairs:
        ra, rb = root(a), root(b)
        if ra == rb:
            return False
        parent[ra] = rb
    nbrs = {v: [] for v in range(N)}
    for a, b in dpairs:
        nbrs[a].append(b)
        nbrs[b].append(a)
    for p in range(N):
        if len(nbrs[p]) >= 3:
            ordered = sorted(nbrs[p], key=lambda x: (x - p) % N)
            if any(len(nbrs[q]) != 1 for q in ordered[1:-1]):
                return False
    return True


# two-circle constraints as 4-tuples of pair indices (pr, qr, ps, qs)
TC = []
for p, q in PAIRS:
    rest = [x for x in range(N) if x not in (p, q)]
    for r, s in itertools.combinations(rest, 2):
        if between(p, q, r) == between(p, q, s):
            TC.append((pid(p, r), pid(q, r), pid(p, s), pid(q, s)))

SYM = [tuple((i + k) % N for i in range(N)) for k in range(N)] + \
      [tuple((k - i) % N for i in range(N)) for k in range(N)]


def canon_labels(col):
    mp = {0: 0}
    out = []
    for v in col:
        if v not in mp:
            mp[v] = len(mp)
        out.append(mp[v])
    return tuple(out)


def act(col, g):
    out = [0] * 15
    for k, (a, b) in enumerate(PAIRS):
        out[pid(g[a], g[b])] = col[k]
    return out


def orbit_key(col):
    return min(canon_labels(act(col, g)) for g in SYM)


def main():
    count = 0
    orbits = set()
    for zbits in range(1 << 6):
        Z = [k for i, k in enumerate(sorted(TWO)) if zbits >> i & 1]
        dpairs = [PAIRS[k] for k in sorted(DIAG | set(Z))]
        if not d_ok(dpairs):
            continue
        col = [None] * 15
        for k in DIAG | set(Z):
            col[k] = 0
        rest = [k for k in FREE if k not in Z]   # lexicographic order
        # constraints whose four pairs are all assigned once position i of `rest` is assigned
        pos = {k: i for i, k in enumerate(rest)}
        check = [[] for _ in rest]
        fixed0 = DIAG | set(Z)
        for t in TC:
            m = max((pos[k] for k in t if k in pos), default=-1)
            if m < 0:
                if col[t[0]] == col[t[2]] and col[t[1]] == col[t[3]]:
                    break
            else:
                check[m].append(t)
        else:
            def rec(i, used):
                nonlocal count
                if i == len(rest):
                    count += 1
                    orbits.add(orbit_key(col))
                    return
                k = rest[i]
                for v in range(1, min(used + 1, 4) + 1):
                    col[k] = v
                    if all(not (col[a] == col[c] and col[b] == col[d]) for a, b, c, d in check[i]):
                        rec(i + 1, max(used, v))
                col[k] = None
            rec(0, 0)
    print('colourings', count, 'orbits', len(orbits), flush=True)
    here = os.path.dirname(os.path.abspath(__file__))
    f1 = os.environ.get('B2FOR_DIR', os.path.join(here, '..', '..', 'B2for'))
    fn = os.path.join(f1, 'f1_reps.json')
    if os.path.exists(fn):
        reps = json.load(open(fn))['reps']
        theirs = {orbit_key(tuple(c)) for c in reps}
        print('f1_reps.json orbits', len(reps), 'distinct', len(theirs),
              'same orbit set' if theirs == orbits else 'ORBIT SETS DIFFER', flush=True)
        if theirs != orbits:
            print('only here', len(orbits - theirs), 'only there', len(theirs - orbits))
            sys.exit(1)


if __name__ == '__main__':
    main()
