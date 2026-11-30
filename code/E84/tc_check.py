"""Redundancy check: the two-circle rule only speeds things up.  Every level-6 orbit it rejects is
sent to decide.sing as well; all must be rejected by the Groebner test alone.

Usage: tc_check.py make <K>      -> TC_<k>.sing
       tc_check.py summary <K>   (reads TC_<k>.out)
"""
import sys, json, os, collections
from col import decode

ids = json.load(open('L6_twocircle.json'))['twocircle_fail_ids']
K = int(sys.argv[2])
if sys.argv[1] == 'make':
    reps = json.load(open('l6_orbits.json'))['reps']
    here = os.path.dirname(os.path.abspath(__file__))
    fs = [open('TC_%d.sing' % k, 'w') for k in range(K)]
    for f in fs:
        f.write('< "%s";\n' % os.path.join(here, 'decide.sing'))
    for t, i in enumerate(ids):
        fs[t % K].write('decide(%d, 6, intvec(%s));\n' % (i, ','.join(map(str, decode(reps[i], 6)))))
    for f in fs:
        f.write('print("DONE");\nquit;\n')
        f.close()
else:
    st = collections.Counter()
    seen = set()
    for k in range(K):
        lines = open('TC_%d.out' % k).read().split('\n')
        assert 'DONE' in lines
        for l in lines:
            if l and l != 'DONE':
                i, v = l.split(' ', 2)[:2]
                seen.add(int(i))
                st[v] += 1
    assert seen == set(ids)
    print('two-circle rejections: %d; also rejected by the Groebner test: %d (minors %d, after saturation %d); '
          'Groebner survivors among them: %d' % (len(ids), st['P0'] + st['P1'], st['P0'], st['P1'], st['S']))
    red = st['S'] == 0 and st['P0'] + st['P1'] == len(ids)
    print('TWO-CIRCLE RULE REDUNDANT: %s' % red)
    sys.exit(0 if red else 1)
