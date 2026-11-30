"""Edge colourings of complete graphs K_n with the colours 0..3 (colour = distance class).

Pairs of {0..n-1} are listed in colex order (0,1),(0,2),(1,2),(0,3),(1,3),(2,3),...,(n-2,n-1), so the
pairs of {0..k-1} are a prefix of the pairs of {0..n-1}: adding a vertex k appends the colours of
(0,k),...,(k-1,k).  A colouring is a tuple/array of m = n(n-1)/2 colours; its code is the base-4
number with the first pair as the most significant digit.

The symmetry group is S_n (relabel points) x S_4 (relabel colours).  Two canonical forms are given:
  canon_brute(c)  : minimum code over the whole group (used for n <= 6, and to test canon_refined);
  canon_refined(c): minimum code over the images whose vertex and colour invariants are sorted
                    (see the docstring); equal for two colourings iff they are isomorphic.
"""
import itertools, collections, math
import numpy as np

COLOURS = 4
CPERMS = np.array(list(itertools.permutations(range(COLOURS))), dtype=np.int8)  # 24 x 4


def pairs(n):
    return [(i, j) for j in range(n) for i in range(j)]


def pidx(i, j):
    if i > j:
        i, j = j, i
    return j * (j - 1) // 2 + i


def weights(m):
    return np.array([4 ** (m - 1 - k) for k in range(m)], dtype=np.int64)


def min_code(D):
    """Code of the lexicographically smallest row of a 2-D array of colour digits (= the smallest
    base-4 code); rows longer than 31 digits are compared as (high part, low part) in int64."""
    D = np.asarray(D, dtype=np.int64)
    m = D.shape[1]
    if m <= 31:
        return int((D * weights(m)).sum(axis=1).min())
    hi = (D[:, :m - 31] * weights(m - 31)).sum(axis=1)
    lo = (D[:, m - 31:] * weights(31)).sum(axis=1)
    mh = hi.min()
    return int(mh) * 4 ** 31 + int(lo[hi == mh].min())


def code(c):
    m = len(c)
    return int(sum(int(c[k]) * 4 ** (m - 1 - k) for k in range(m)))


def decode(x, n):
    m = n * (n - 1) // 2
    out = [0] * m
    for k in range(m - 1, -1, -1):
        out[k] = x % 4
        x //= 4
    return tuple(out)


_QCACHE = {}


def vertex_pair_perms(n):
    """Q[s] for every s in S_n: the image of colouring c under the point relabelling i -> s[i] is c[Q[s]]."""
    if n in _QCACHE:
        return _QCACHE[n]
    P = pairs(n)
    perms = list(itertools.permutations(range(n)))
    Q = np.zeros((len(perms), len(P)), dtype=np.int16)
    for a, s in enumerate(perms):
        for k, (i, j) in enumerate(P):
            Q[a, pidx(s[i], s[j])] = k
    _QCACHE[n] = (perms, Q)
    return perms, Q


def all_image_codes(c, n):
    """Codes of all |S_n| * 24 images of colouring c (with repetitions)."""
    perms, Q = vertex_pair_perms(n)
    c = np.asarray(c, dtype=np.int8)
    m = len(c)
    W = weights(m)
    CQ = c[Q]                       # (n!, m) vertex images
    imgs = CPERMS[:, CQ]            # (24, n!, m): CPERMS[p][CQ] = colour relabelling p applied
    # CPERMS[:, CQ] indexes axis 1 of CPERMS with CQ -> shape (24, n!, m)
    return (imgs.astype(np.int64) * W).sum(axis=-1).ravel()


def canon_brute(c, n):
    return int(all_image_codes(c, n).min())


# ---- refined canonical form ---------------------------------------------------------------------
_PACACHE = {}


def _perm_array(n):
    if n not in _PACACHE:
        perms, _ = vertex_pair_perms(n)
        _PACACHE[n] = np.array(perms, dtype=np.int16)
    return _PACACHE[n]


def _cmatrix(c, n):
    M = np.full((n, n), -1, dtype=np.int64)
    for k, (i, j) in enumerate(pairs(n)):
        M[i, j] = M[j, i] = c[k]
    return M


def _refine(M, n):
    """Colour refinement of the points of a coloured complete graph (colours fixed).
    Returns a list of integer ranks (equal rank = same invariant); equivariant under point relabelling."""
    inv = [tuple(int((M[v] == a).sum()) for a in range(COLOURS)) for v in range(n)]
    ranks = _rank(inv)
    while True:
        new = [(ranks[v], tuple(sorted((int(M[v, w]), ranks[w]) for w in range(n) if w != v))) for v in range(n)]
        nr = _rank(new)
        if len(set(nr)) == len(set(ranks)):
            return nr
        ranks = nr


def _rank(items):
    order = sorted(set(items))
    pos = {x: i for i, x in enumerate(order)}
    return [pos[x] for x in items]


def _cell_perms(ranks, n):
    """All point relabellings s (s[v] = new label of v) that list the points in non-decreasing rank."""
    cells = {}
    for v in range(n):
        cells.setdefault(ranks[v], []).append(v)
    keys = sorted(cells)
    blocks = []
    start = 0
    for r in keys:
        vs = cells[r]
        blocks.append((vs, list(range(start, start + len(vs)))))
        start += len(vs)
    out = []
    for choice in itertools.product(*[itertools.permutations(pos) for vs, pos in blocks]):
        s = [0] * n
        for (vs, pos), pp in zip(blocks, choice):
            for v, p in zip(vs, pp):
                s[v] = p
        out.append(s)
    return out


def _allowed_Q(ranks, n):
    """Pair-index arrays Q[s] (image of a colouring d under s is d[Q[s]]) for all point relabellings s
    that list the points in non-decreasing rank (s[v] lies in the block of positions of v's rank).
    Enumerated directly when there are few, else selected from the table of all n! permutations;
    both routes give the same set."""
    m = n * (n - 1) // 2
    P = pairs(n)
    cnt = collections.Counter(ranks)
    nperm = 1
    for r in cnt.values():
        nperm *= math.factorial(r)
    if nperm <= 720:
        S = _cell_perms(ranks, n)
        Q = np.zeros((len(S), m), dtype=np.int64)
        for a, s in enumerate(S):
            for k, (i, j) in enumerate(P):
                Q[a, pidx(s[i], s[j])] = k
        return Q
    perms, QA = vertex_pair_perms(n)
    PA = _perm_array(n)
    lo, start = {}, 0
    for r in sorted(cnt):
        lo[r] = start
        start += cnt[r]
    LO = np.array([lo[ranks[v]] for v in range(n)])
    HI = np.array([lo[ranks[v]] + cnt[ranks[v]] for v in range(n)])
    mask = ((PA >= LO) & (PA < HI)).all(axis=1)
    Q = QA[mask].astype(np.int64)
    assert len(Q) == nperm
    return Q


def canon_refined(c, n):
    """Canonical code under S_n x S_4.

    Allowed images: first relabel colours by a permutation p such that the colour-class sizes of p(c)
    are non-increasing in the colour index; then relabel points by a permutation listing the points
    in non-decreasing order of their colour-refinement rank in p(c).  Both conditions are properties
    of the image alone (sizes and refinement ranks are isomorphism invariants), so the set of allowed
    images is the same for isomorphic colourings, and its minimum code is a canonical form.
    """
    c = np.asarray(c, dtype=np.int64)
    sizes = [int((c == a).sum()) for a in range(COLOURS)]
    best = None
    for p in CPERMS:
        # p maps old colour a -> p[a]; the class of new colour p[a] has size sizes[a]
        newsize = [0] * COLOURS
        for a in range(COLOURS):
            newsize[p[a]] = sizes[a]
        if any(newsize[i] < newsize[i + 1] for i in range(COLOURS - 1)):
            continue
        pc = p.astype(np.int64)[c]
        Q = _allowed_Q(_refine(_cmatrix(pc, n), n), n)
        b = min_code(pc[Q])
        if best is None or b < best:
            best = b
    return best


def canon_points(c, n):
    """Canonical code under S_n alone (colours fixed), e.g. for colourings whose colours are ranked by
    value.  Same construction as canon_refined with only the identity colour relabelling."""
    c = np.asarray(c, dtype=np.int64)
    Q = _allowed_Q(_refine(_cmatrix(c, n), n), n)
    return min_code(c[Q])


def two_circle_ok(c, n):
    """Two circles with distinct centres p, q meet in at most two points: for every pair p, q at most
    two other points x share the same pair of colours (c(xp), c(xq))."""
    M = _cmatrix(np.asarray(c), n)
    for p, q in itertools.combinations(range(n), 2):
        seen = {}
        for x in range(n):
            if x == p or x == q:
                continue
            key = (int(M[x, p]), int(M[x, q]))
            seen[key] = seen.get(key, 0) + 1
            if seen[key] > 2:
                return False
    return True


def sub_index(n, keep):
    """Indices into a K_n colouring of the pairs of the sub-colouring on the sorted point list keep
    (relabelled 0..len(keep)-1 in increasing order)."""
    keep = sorted(keep)
    return [pidx(keep[a], keep[b]) for (a, b) in pairs(len(keep))]
