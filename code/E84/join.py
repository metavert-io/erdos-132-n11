"""Join step: from the survivors of level n-1 build every colouring of K_n all of whose one-point
deletions survive at level n-1 (and, for n = 8, all of whose 6-point subsets survive at level 6).

Completeness: let X be a colouring of K_n all of whose (n-1)-point deletions are isomorphic to
survivors.  Then X - {n-1} is isomorphic to a survivor representative R; relabelling the points
0..n-2 and the colours of X accordingly (the colours of the new pairs move with them) gives a
colouring isomorphic to X of the form R + v, v in {0..3}^(n-1) the colours of (0,n-1),...,(n-2,n-1).
So looping over all R and all 4^(n-1) vectors v reaches every such X up to isomorphism.

Membership of an (n-1)-point sub-colouring is decided by its canonical form (n-1 >= 7) or, for
6-point sub-colourings, by a table of all codes of all labelled versions of the level-6 survivors
(every image of every survivor under S_6 x S_4 is marked).

Usage: join.py <n> <survivors of level n-1 .json> <level-6 survivors .json> <out.json> [--expect-empty]
(--expect-empty: exit with status 1 unless no orbit is found, used at n = 10)
"""
import sys, json, time, itertools
import numpy as np
from col import *


def l6_table(l6file):
    reps = json.load(open(l6file))['reps']
    T = np.zeros(4 ** 15, dtype=bool)
    for x in reps:
        T[all_image_codes(decode(x, 6), 6)] = True
    return T, len(reps)


def main():
    n, fprev, f6, fout = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    expect_empty = '--expect-empty' in sys.argv[5:]
    t0 = time.time()
    T6, n6 = l6_table(f6)
    prev = json.load(open(fprev))
    assert prev['n'] == n - 1
    prevreps = prev['reps']
    prevset = set(prevreps) if n - 1 > 6 else None
    if prevset is not None:
        # the representatives of level n-1 must be canonical codes for the lookup below
        for x in prevreps:
            assert canon_refined(decode(x, n - 1), n - 1) == x
    m0 = (n - 1) * (n - 2) // 2
    m = n * (n - 1) // 2
    V = np.array(list(itertools.product(range(4), repeat=n - 1)), dtype=np.int64)   # 4^(n-1) x (n-1)
    W15 = weights(15)
    # 6-point subsets that contain the new point n-1
    six = [sub_index(n, list(T) + [n - 1]) for T in itertools.combinations(range(n - 1), 5)]
    # (n-1)-point deletions X - {i}, i < n-1
    dele = [sub_index(n, [v for v in range(n) if v != i]) for i in range(n - 1)]
    stats = dict(prev=len(prevreps), vectors=len(V), pass6=0, passdel=0)
    out = set()
    for x in prevreps:
        R = np.array(decode(x, n - 1), dtype=np.int64)
        X = np.concatenate([np.broadcast_to(R, (len(V), m0)), V], axis=1)       # 4^(n-1) x m
        ok = np.ones(len(V), dtype=bool)
        for S in six:
            ok &= T6[(X[:, S] * W15).sum(axis=1)]
        X = X[ok]
        stats['pass6'] += len(X)
        for row in X:
            if prevset is not None:
                good = True
                for S in dele:
                    if canon_refined(row[S], n - 1) not in prevset:
                        good = False
                        break
                if not good:
                    continue
            stats['passdel'] += 1
            out.add(canon_refined(row, n))
    reps = sorted(out)
    json.dump({'n': n, 'reps': reps, 'stats': stats}, open(fout, 'w'))
    print('level %d join: %d survivors of level %d (level-6 survivors: %d), %d vectors each; '
          '%d pass the 6-point test, %d pass the %d-point deletion test%s; %d orbits; time %.1fs'
          % (n, len(prevreps), n - 1, n6, len(V), stats['pass6'], stats['passdel'], n - 1,
             ' (for n = 7 the deletions are the 6-point subsets)' if n == 7 else '', len(reps),
             time.time() - t0))
    if expect_empty and reps:
        print('EXPECTED NO ORBIT AT LEVEL %d' % n)
        sys.exit(1)


if __name__ == '__main__':
    main()
