"""Positive controls: every 6-, 7- and 8-point subset with at most four distances of a family of known
planar sets (exact coordinates, models.py) must be among the survivors of its level.

Control sets: the 39 bases of Branch B1 and the four 9-point models; Wei's lattice sets W1-W3;
regular N-gons (N = 5..16) with and without centre; triangular-lattice patches (the hexagon of radius 2,
19 points, and a 4 x 4 rhombus); square-lattice patches (3 x 3, 3 x 4, 4 x 4).

Usage: controls.py L6_surv.json L7_surv.json L8_surv.json
"""
import sys, json, itertools, time
from sage.all import CyclotomicField
from col import canon_brute, canon_refined, pairs
import models as MO


def control_sets():
    S = []
    for name, K, P in MO.bases39():
        S.append(('base ' + name, P))
    for name, (K, P) in MO.nine_point_models().items():
        S.append(('nine ' + name, P))
    for name, pts in MO.WPTS.items():
        S.append((name, MO.lattice6(pts)[1]))
    for N in range(5, 17):
        S.append(('R%d' % N, MO.regular(N)[1]))
        S.append(('R%d+' % N, MO.regular(N, centre=True)[1]))
    hexpatch = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if abs(x + y) <= 2]
    S.append(('tri-hex19', MO.lattice6(hexpatch)[1]))
    S.append(('tri-rhombus16', MO.lattice6([(x, y) for x in range(4) for y in range(4)])[1]))
    K4 = CyclotomicField(4)
    i = K4.gen()
    for a, b in ((3, 3), (3, 4), (4, 4)):
        S.append(('sq%dx%d' % (a, b), [K4(x) + K4(y) * i for x in range(a) for y in range(b)]))
    return S


def main():
    L = {6: set(json.load(open(sys.argv[1]))['reps']), 7: set(json.load(open(sys.argv[2]))['reps']),
         8: set(json.load(open(sys.argv[3]))['reps'])}
    t0 = time.time()
    cache = {}
    tested = {6: 0, 7: 0, 8: 0}
    missing = {6: 0, 7: 0, 8: 0}
    distinct = {6: set(), 7: set(), 8: set()}
    for name, P in control_sets():
        lab, vals = MO.dist_labels(P)
        n = len(P)
        line = []
        for k in (6, 7, 8):
            if k > n:
                continue
            PR = pairs(k)
            t = mi = 0
            for sub in itertools.combinations(range(n), k):
                labs = [lab[sub[a]][sub[b]] for (a, b) in PR]
                used = sorted(set(labs))
                if len(used) > 4:
                    continue
                ren = {u: r for r, u in enumerate(used)}
                c = tuple(ren[x] for x in labs)
                key = (k, c)
                if key not in cache:
                    cache[key] = canon_brute(c, k) if k == 6 else canon_refined(c, k)
                cc = cache[key]
                t += 1
                distinct[k].add(cc)
                if cc not in L[k]:
                    mi += 1
                    print('  MISSING level %d: %s subset %s' % (k, name, sub))
            tested[k] += t
            missing[k] += mi
            line.append('%d-subsets with <=4 distances %d (missing %d)' % (k, t, mi))
        print('%-16s %2d points, %d distances: %s' % (name, n, len(vals), '; '.join(line)), flush=True)
    for k in (6, 7, 8):
        print('level %d: %d subsets tested, %d distinct survivor orbits hit (of %d survivors), missing %d'
              % (k, tested[k], len(distinct[k] & L[k]), len(L[k]), missing[k]))
    print('CONTROLS %s; time %.1fs' % ('OK' if sum(missing.values()) == 0 else 'FAILED', time.time() - t0))
    sys.exit(0 if sum(missing.values()) == 0 else 1)


if __name__ == '__main__':
    main()
