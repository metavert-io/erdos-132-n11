"""F2 combinatorial join: octagon colourings (0..7 = a1 a2 a3 a4 b1 b2 b3 b4, diameters (i,i+4)) all of
whose four 3-diameter sub-hexagons are F1 survivors (up to D6 and relabelling), satisfying the octagon
two-circle constraints and the D-graph rules (extra D only on 3-step chords, pairwise meeting, forest,
F4, <= 3 extras).  Output: D8-orbit representatives (labels 1..4 by first occurrence in pair order).
Usage: f2_join.py surv.json out.json [--minvals=4]
Completeness: every octagon colouring has H_drop{3,7} equal to some D6-image of a survivor rep (all 12
images are tried); the pairs (3|7, {0,1,4,5}) are then forced by H_drop{2,6} (lookup over all survivor
images matching the known 4 pairs, with every injective extension of the label map), and the pairs
(3|7, {2,6}) by H_drop{1,5}; H_drop{0,4} is checked at the end.
"""
import sys, json, time, itertools
from common import *

surv = [tuple(c) for c in json.load(open(sys.argv[1]))]
OUT = sys.argv[2]
MINV = 4
for a in sys.argv:
    if a.startswith('--minvals='):
        MINV = int(a[10:])
f1 = json.load(open('f1_reps.json'))
order6 = f1['order']
P6 = pairs_of(6); idx6 = {pq: k for k, pq in enumerate(P6)}
G6 = dihedral(6)
survset = set(surv)
for c in surv:
    assert canon(c, 6, G6, idx6, order6) == c
images = set()
for c in surv:
    for g in G6:
        images.add(normalize(image(c, g, 6, idx6), order6))
images = sorted(images)

n = 8
P8 = pairs_of(8); idx8 = {pq: k for k, pq in enumerate(P8)}
def i8(a, b):
    return idx8[(min(a, b), max(a, b))]
DIAM8 = {i8(i, i + 4) for i in range(4)}
THREE8 = {i8(i, (i + 3) % 8) for i in range(8)}
G8 = dihedral(8)
order8 = list(range(len(P8)))
cons8 = two_circle_constraints(8)

def subpts(k):
    return [x for x in range(8) if x not in (k, k + 4)]
def hex_pairs_to_oct(pts):
    return [i8(pts[a], pts[b]) for (a, b) in P6]
EMB = {k: hex_pairs_to_oct(subpts(k)) for k in range(4)}

def pattern(vals):
    mp = {0: 0}; out = []
    for v in vals:
        if v not in mp:
            mp[v] = len(mp)
        out.append(mp[v])
    return tuple(out)

def build_index(k, known_oct_pairs):
    """index survivor images C (as colourings of sub-hexagon k) by pattern on the known pairs."""
    emb = EMB[k]
    inv = {o: h for h, o in enumerate(emb)}
    Kh = [inv[o] for o in known_oct_pairs]
    ind = {}
    for C in images:
        ind.setdefault(pattern([C[h] for h in Kh]), []).append(C)
    return ind, Kh

def extend_maps(C, Kh, gvals, used_global):
    """All injective label maps phi (C labels -> global labels), phi(0)=0, phi(C[Kh[i]]) = gvals[i],
    other C labels -> global labels not in phi(K) (existing or fresh), total <= 4 labels."""
    phi = {0: 0}
    for h, g in zip(Kh, gvals):
        phi[C[h]] = g
    others = []
    for v in C:
        if v not in phi and v not in others:
            others.append(v)
    imgK = set(phi.values())
    exist = [g for g in sorted(used_global) if g not in imgK]
    fresh = [g for g in range(1, 5) if g not in used_global]
    targets = exist + fresh
    for tup in itertools.permutations(targets, len(others)):
        ph = dict(phi)
        for v, g in zip(others, tup):
            ph[v] = g
        yield ph

def cons_ok(col):
    for (x, y, z, w) in cons8:
        a, b, c, d = col[x], col[y], col[z], col[w]
        if a is None or b is None or c is None or d is None:
            continue
        if a == c and b == d:
            return False
    return True

def dok(col):
    for k, v in enumerate(col):
        if v == 0 and k not in DIAM8 and k not in THREE8:
            return False
    return True

def in_surv(col, k):
    sub = tuple(col[o] for o in EMB[k])
    return canon(sub, 6, G6, idx6, order6) in survset

# step 2: sub-hexagon k=2 (drop {2,6}), points [0,1,3,4,5,7]; known pairs among {0,1,4,5}
K2 = [i8(0, 1), i8(4, 5), i8(1, 4), i8(0, 5)]
ind2, Kh2 = build_index(2, K2)
# step 3: sub-hexagon k=1 (drop {1,5}), points [0,2,3,4,6,7]
K3 = [i8(0, 2), i8(4, 6), i8(2, 4), i8(0, 6), i8(3, 0), i8(3, 4), i8(7, 0), i8(7, 4)]
ind3, Kh3 = build_index(1, K3)

t0 = time.time()
found = set()
stats = dict(h123=0, step2=0, step3=0, final=0)
emb3 = EMB[3]
for H in images:
    col = [None] * len(P8)
    for h, o in enumerate(emb3):
        col[o] = H[h]
    for k in DIAM8:
        col[k] = 0
    if not dok([v if v is not None else 1 for v in col]):
        continue
    stats['h123'] += 1
    used = {v for v in H if v != 0}
    g2 = [col[o] for o in K2]
    for C in ind2.get(pattern(g2), []):
        for ph in extend_maps(C, Kh2, g2, used):
            col2 = list(col)
            for h, o in enumerate(EMB[2]):
                v = ph[C[h]]
                if col2[o] is None:
                    col2[o] = v
                else:
                    assert col2[o] == v
            if not dok([v if v is not None else 1 for v in col2]) or not cons_ok(col2):
                continue
            stats['step2'] += 1
            used2 = {v for v in col2 if v}
            g3 = [col2[o] for o in K3]
            for C3 in ind3.get(pattern(g3), []):
                for ph3 in extend_maps(C3, Kh3, g3, used2):
                    col3 = list(col2)
                    for h, o in enumerate(EMB[1]):
                        v = ph3[C3[h]]
                        if col3[o] is None:
                            col3[o] = v
                        else:
                            assert col3[o] == v
                    assert None not in col3
                    if not dok(col3) or not cons_ok(col3):
                        continue
                    stats['step3'] += 1
                    if not (in_surv(col3, 0) and in_surv(col3, 1) and in_surv(col3, 2) and in_surv(col3, 3)):
                        continue
                    if len({v for v in col3 if v}) < MINV:
                        continue
                    dp = [P8[k] for k, v in enumerate(col3) if v == 0]
                    if not dgraph_ok(8, dp):
                        continue
                    stats['final'] += 1
                    found.add(canon(tuple(col3), 8, G8, idx8, order8))
print('stats', stats, 'octagon orbit reps', len(found), 'time %.1f' % (time.time() - t0), flush=True)
json.dump(sorted(found), open(OUT, 'w'))
