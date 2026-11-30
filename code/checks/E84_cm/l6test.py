"""Second implementation, level 6: Cayley-Menger + Rabinowitsch test (cmtest.py) on every orbit.

Usage: l6test.py <k> <K>   -> e6_test_<k>.json (survivors among part k of K, with their bases)
       l6test.py merge <K> -> e6_surv.json
"""
import sys, json, time
from bf import pair_pos
from cmtest import pruned


def run(k, K):
    reps = [tuple(x) for x in json.load(open('e6_orbits.json'))]
    pos = pair_pos(6)
    t0 = time.time()
    surv = []
    nt = 0
    for i in range(k, len(reps), K):
        nt += 1
        pr, G = pruned(reps[i], 6, pos)
        if not pr:
            surv.append([i, list(reps[i]), [str(g) for g in G]])
    json.dump({'k': k, 'K': K, 'tested': list(range(k, len(reps), K)), 'surv': surv}, open('e6_test_%d.json' % k, 'w'))
    print('part %d of %d: tested %d, survivors %d, time %.0fs' % (k, K, nt, len(surv), time.time() - t0))


def merge(K):
    reps = json.load(open('e6_orbits.json'))
    rows, tested = [], []
    for k in range(K):
        d = json.load(open('e6_test_%d.json' % k))
        assert d['k'] == k and d['K'] == K
        rows += d['surv']
        tested += d['tested']
    assert sorted(tested) == list(range(len(reps))), 'shards do not cover every orbit exactly once'
    rows.sort()
    ids = [r[0] for r in rows]
    assert len(set(ids)) == len(ids)
    json.dump({'n': 6, 'reps': [r[1] for r in rows], 'gb': [r[2] for r in rows]}, open('e6_surv.json', 'w'))
    print('level 6: %d orbits tested, %d survive the Cayley-Menger test' % (len(reps), len(rows)))


if __name__ == '__main__':
    if sys.argv[1] == 'merge':
        merge(int(sys.argv[2]))
    else:
        run(int(sys.argv[1]), int(sys.argv[2]))
