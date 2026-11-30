# Independent check: extensions of the regular heptagon R7 (circumradius 1 here; diameter
# D = long diagonal) by points none at distance D from anything, all distances <= D, keeping
# <= 5 distances in total (R7 has 3: a, b, D, so <= 2 new values).
# Pigeonhole: a new point q != centre is equidistant from at most 2 vertices (3 equidistant points
# of a circle force the centre), so each of its <= 4 available values (a, b, n1, n2) occurs <= 2
# times among its 7 vertex distances, hence >= 3 vertices are at distance a or b: q is the
# unique solution of a linear system from 3 vertices with radii in {a, b}. Everything exact in Q(zeta7).
import itertools, sys
from sage.all import CyclotomicField, QQbar, matrix, vector

K = CyclotomicField(7); z = K.gen()
conj = K.hom([z ** 6])
P = [z ** k for k in range(7)]
def d2(p, q):
    return (p - q) * conj(p - q)
a2 = d2(P[0], P[1]); b2 = d2(P[0], P[2]); D2 = d2(P[0], P[3])
A = lambda x: QQbar(x)
assert A(a2) < A(b2) < A(D2)
known = [a2, b2]

def cand_ok(q):
    ds = [d2(q, p) for p in P]
    if any(d == 0 for d in ds): return None, 'vertex'
    if any(d == D2 for d in ds): return None, 'dist=D'
    if any(A(d).real() > A(D2).real() for d in ds): return None, '>D'
    new = []
    for d in ds:
        if d in known: continue
        if d not in new: new.append(d)
    if len(new) > 2: return None, '>2 new'
    return (ds, new), 'ok'

cands = []
stats = {}
def add(q, tag):
    res, why = cand_ok(q)
    stats[why] = stats.get(why, 0) + 1
    if res is None: return
    if any(q == c[0] for c in cands): return
    cands.append((q, res[0], res[1], tag))

add(K(0), 'centre')
nsolve = 0; ncons = 0
for (i, j, k) in itertools.combinations(range(7), 3):
    for (ri, rj, rk) in itertools.product(known, repeat=3):
        M = matrix(K, [[-(conj(P[i]) - conj(P[j])), -(P[i] - P[j])],
                       [-(conj(P[i]) - conj(P[k])), -(P[i] - P[k])]])
        rhs = vector(K, [ri - rj, ri - rk])
        assert M.det() != 0
        q, qb = M.solve_right(rhs)
        nsolve += 1
        assert qb == conj(q)
        if d2(q, P[i]) != ri: continue
        ncons += 1
        add(q, (i, j, k, ri == a2 and 'a' or 'b', rj == a2 and 'a' or 'b', rk == a2 and 'a' or 'b'))

print('linear solves:', nsolve, ' consistent:', ncons, ' rejection stats:', stats)
print('single-point candidates (exactly distinct):', len(cands))
for q, ds, new, tag in cands:
    print('  q=%s  tag=%s  #new=%d  new sq values=%s' % (A(q).n(digits=8), tag, len(new), [A(x).real().n(digits=8) for x in new]))

# exhaustive extension search over subsets of candidates of size 1..4
def pair_ok(S):
    newset = []
    for c in S:
        for v in c[2]:
            if v not in newset: newset.append(v)
    for c1, c2 in itertools.combinations(S, 2):
        d = d2(c1[0], c2[0])
        if d == 0 or d == D2 or A(d).real() > A(D2).real(): return False
        if d in known: continue
        if d not in newset: newset.append(d)
    return len(newset) <= 2

best = {}
for m in range(1, 5):
    good = [S for S in itertools.combinations(range(len(cands)), m) if pair_ok([cands[i] for i in S])]
    best[m] = good
    print('extensions by %d points: %d' % (m, len(good)), [[cands[i][3] for i in S] for S in good][:10])
