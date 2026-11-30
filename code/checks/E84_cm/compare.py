"""Compare the two implementations level by level: the survivors of ../E84 (codes of col.py's
canonical forms) are converted to this implementation's brute-force canonical forms and compared as
sets with this implementation's survivors.

Usage: compare.py <dir of the first implementation>
"""
import sys, json, os
from bf import canon


def decode(x, n):
    m = n * (n - 1) // 2
    out = []
    for _ in range(m):
        out.append(x % 4)
        x //= 4
    return tuple(reversed(out))


d1 = sys.argv[1]
ok = True
first6 = {decode(x, 6) for x in json.load(open(os.path.join(d1, 'l6_orbits.json')))['reps']}
second6 = {tuple(x) for x in json.load(open('e6_orbits.json'))}
print('level 6 orbits: scan %d, augmentation %d, identical: %s' % (len(first6), len(second6), first6 == second6))
ok &= first6 == second6
for n, f1, f2 in ((6, 'L6_surv.json', 'e6_surv.json'), (7, 'L7_surv.json', 'e7_surv.json'),
                  (8, 'L8_surv.json', 'e8_surv.json'), (9, 'L9_surv.json', 'e9_surv.json'),
                  (10, 'L10_cand.json', 'e10_cand.json')):
    a = {canon(decode(x, n), n) for x in json.load(open(os.path.join(d1, f1)))['reps']}
    key = 'candidates' if n == 10 else 'reps'
    b = {tuple(x) for x in json.load(open(f2))[key]}
    print('level %d survivors: first %d, second %d, identical: %s' % (n, len(a), len(b), a == b))
    ok &= a == b
print('IMPLEMENTATIONS AGREE: %s' % ok)
sys.exit(0 if ok else 1)
