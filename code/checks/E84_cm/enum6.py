"""Second implementation, level 6: orbits of 4-colourings of K_6 by augmentation.

Every colouring of K_k is a colouring of K_(k-1) (delete the last point) plus the colours of the k-1
new pairs, so the canonical forms of all one-point extensions of one representative per orbit of
level k-1 are all orbits of level k.  Canonical form = smallest image over all of S_k x S_4 (bf.py).
Each level's count is compared with Burnside's lemma.  Level 6 is split into shards for speed.

Usage: enum6.py lower                -> e6_lower.json (levels 2..5)
       enum6.py shard <k> <K>        -> e6_shard_<k>.json (orbits of level 6 from part k of K)
       enum6.py merge <K>            -> e6_orbits.json
"""
import sys, json, itertools
import numpy as np
from bf import *


def extend(reps, k):
    out = set()
    for r in reps:
        for v in itertools.product(range(4), repeat=k - 1):
            out.add(canon(tuple(r) + v, k))
    return sorted(out)


def lower():
    lev = {2: [(0,)]}
    assert burnside_count(2) == 1
    for k in range(3, 6):
        lev[k] = extend(lev[k - 1], k)
        b = burnside_count(k)
        print('level %d: %d orbits, Burnside %d' % (k, len(lev[k]), b))
        assert len(lev[k]) == b
    json.dump({str(k): v for k, v in lev.items()}, open('e6_lower.json', 'w'))


def shard(k, K):
    reps5 = [tuple(r) for r in json.load(open('e6_lower.json'))['5']]
    A = table(6)
    out = set()
    for r in reps5[k::K]:
        for v in itertools.product(range(4), repeat=5):
            c = np.array(r + v, dtype=np.int8)
            imgs = PERM4[:, c[A]].reshape(-1, 15)
            out.add(lexmin_rows(imgs))
    json.dump(sorted(out), open('e6_shard_%d.json' % k, 'w'))
    print('shard %d of %d: %d level-5 representatives, %d level-6 orbits' % (k, K, len(reps5[k::K]), len(out)))


def merge(K):
    out = set()
    for k in range(K):
        out.update(tuple(x) for x in json.load(open('e6_shard_%d.json' % k)))
    b = burnside_count(6)
    print('level 6: %d orbits, Burnside %d' % (len(out), b))
    assert len(out) == b
    json.dump(sorted(out), open('e6_orbits.json', 'w'))


if __name__ == '__main__':
    if sys.argv[1] == 'lower':
        lower()
    elif sys.argv[1] == 'shard':
        shard(int(sys.argv[2]), int(sys.argv[3]))
    else:
        merge(int(sys.argv[2]))
