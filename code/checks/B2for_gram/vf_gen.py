import json, sys
sys.path.insert(0, '.')
from vf_common import *
import os
B2FOR = os.environ.get('B2FOR_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'B2for'))
d = json.load(open(os.path.join(B2FOR, 'f1_reps.json')))
reps = [tuple(c) for c in d['reps']]
print('reps', len(reps))
bad = [i for i, c in enumerate(reps) if not valid(c)]
print('invalid', len(bad))
can = {}
for i, c in enumerate(reps):
    k = mycanon(c)
    can.setdefault(k, []).append(i)
print('distinct orbits (my canon)', len(can), 'dupes', sum(1 for v in can.values() if len(v) > 1))
json.dump({'canon': [list(k) for k in can], 'idx': [v[0] for v in can.values()]}, open('vf_canon.json', 'w'))
# write Singular chunk files: NCH chunks
NCH = int(sys.argv[1]) if len(sys.argv) > 1 else 2
for ch in range(NCH):
    with open('vf_reps_%d.sing' % ch, 'w') as f:
        for i in range(ch, len(reps), NCH):
            f.write('decide(%d, intvec(%s));\n' % (i, ','.join(map(str, reps[i]))))
