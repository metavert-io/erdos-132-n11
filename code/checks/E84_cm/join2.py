"""Second implementation, levels 7..10: extend every survivor of level k-1 by one point in all 4^(k-1)
ways; keep an extension only if every 6-point subset through the new point is (a relabelling of) a
level-6 survivor and, for k >= 8, every one-point deletion is a level-(k-1) survivor (brute-force
canonical forms); then the Cayley-Menger test.  (Completeness: as in ../e84/join.py -- deleting the
last point of any colouring all of whose deletions survive gives a survivor, which may be taken to be
the representative itself after relabelling.)

Usage: join2.py <k> <survivors of level k-1 .json> <e6_surv.json> <out.json> [--no-test] [--expect-empty]
(--expect-empty: exit with status 1 unless there is no candidate, used at k = 10)
"""
import sys, json, time, itertools
import numpy as np
from bf import *
from cmtest import pruned


def main():
    k, fprev, f6, fout = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    notest = '--no-test' in sys.argv
    t0 = time.time()
    prev = [tuple(x) for x in json.load(open(fprev))['reps']]
    six = json.load(open(f6))['reps']
    W = np.array([4 ** (14 - i) for i in range(15)], dtype=np.int64)
    img6 = set()
    for r in six:
        img6.update(all_images(tuple(r), 6))
    img6 = np.unique((np.array(sorted(img6), dtype=np.int64) * W).sum(axis=1))   # sorted codes
    prevset = set(prev)
    pos = pair_pos(k)
    # pairs of a 6-subset in the order of pair_list(6): (keep[a], keep[b]) for (a, b) in pair_list(6)
    subs6 = []
    for S in itertools.combinations(range(k - 1), 5):
        keep = list(S) + [k - 1]
        subs6.append([pos[(keep[a], keep[b])] for (a, b) in pair_list(6)])
    V = np.array(list(itertools.product(range(4), repeat=k - 1)), dtype=np.int8)
    cand = set()
    n6 = nd = 0
    for r in prev:
        X = np.concatenate([np.tile(np.array(r, dtype=np.int8), (len(V), 1)), V], axis=1)
        ok = np.ones(len(V), dtype=bool)
        for S in subs6:
            codes = (X[:, S].astype(np.int64) * W).sum(axis=1)
            at = np.minimum(np.searchsorted(img6, codes), len(img6) - 1)
            ok &= img6[at] == codes
            if not ok.any():
                break
        for row in X[ok]:
            n6 += 1
            row = tuple(int(v) for v in row)
            if k >= 8 and any(canon(restrict(row, k, [p for p in range(k) if p != i]), k - 1) not in prevset
                              for i in range(k - 1)):
                continue
            nd += 1
            cand.add(canon(row, k))
    cand = sorted(cand)
    surv, gbs = [], []
    if not notest:
        for c in cand:
            pr, G = pruned(c, k, pos)
            if not pr:
                surv.append(list(c))
                gbs.append([str(g) for g in G])
    json.dump({'n': k, 'reps': surv, 'gb': gbs, 'candidates': [list(c) for c in cand]}, open(fout, 'w'))
    print('level %d: %d survivors of level %d; extensions passing the 6-point test %d, the deletion test %d; '
          '%d orbits; %s; time %.0fs' % (k, len(prev), k - 1, n6, nd, len(cand),
                                         'not tested' if notest else '%d survive the Cayley-Menger test' % len(surv),
                                         time.time() - t0))
    if '--expect-empty' in sys.argv and cand:
        print('EXPECTED NO CANDIDATE AT LEVEL %d' % k)
        sys.exit(1)


if __name__ == '__main__':
    main()
