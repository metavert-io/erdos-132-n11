"""Level 6: every edge colouring of K_6 with colours 0..3, up to S_6 x S_4, one representative per orbit.

Method: scan all 4^15 codes in increasing order with a 'seen' table; an unseen code is the minimum of
its orbit (every smaller code of the same orbit would have marked it), so it is recorded and its whole
orbit (all 17,280 images) is marked.  At the end every code must be seen.  The number of orbits is
checked against Burnside's lemma, computed independently from the cycle structure of each group
element on the 15 pairs.

Output: l6_orbits.json = {"n": 6, "reps": [codes...], "burnside": N}.
Usage: l6_orbits.py [out.json]
"""
import sys, json, time, itertools
from fractions import Fraction
import numpy as np
from col import *


def burnside(n):
    perms, _ = vertex_pair_perms(n)
    P = pairs(n)
    total = 0
    for s in perms:
        img = [pidx(s[i], s[j]) for (i, j) in P]
        seen = [False] * len(P)
        cyc = []
        for k in range(len(P)):
            if not seen[k]:
                l, x = 0, k
                while not seen[x]:
                    seen[x] = True
                    x = img[x]
                    l += 1
                cyc.append(l)
        for p in itertools.permutations(range(COLOURS)):
            f = 1
            for l in cyc:
                cnt = 0
                for a in range(COLOURS):
                    b = a
                    for _ in range(l):
                        b = p[b]
                    cnt += (b == a)
                f *= cnt
            total += f
    q = Fraction(total, len(perms) * 24)
    assert q.denominator == 1
    return int(q)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'l6_orbits.json'
    n, m = 6, 15
    t0 = time.time()
    B = burnside(n)
    print('Burnside: orbits of 4-colourings of K_6 under S_6 x S_4 =', B, flush=True)
    N = 4 ** m
    seen = np.zeros(N, dtype=bool)
    reps = []
    CH = 1 << 22
    for start in range(0, N, CH):
        z = np.flatnonzero(~seen[start:start + CH])
        for off in z:
            x = start + int(off)
            if seen[x]:
                continue
            imgs = all_image_codes(decode(x, n), n)
            assert imgs.min() == x, 'scan order broken'
            seen[imgs] = True
            reps.append(x)
    assert bool(seen.all()), 'some code was never reached'
    print('orbits found by the scan:', len(reps), ' every one of the 4^15 codes covered: True', flush=True)
    assert len(reps) == B, (len(reps), B)
    print('scan count equals Burnside count: True', flush=True)
    json.dump({'n': n, 'reps': reps, 'burnside': B}, open(out, 'w'))
    print('time %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
