"""Write Singular input files for one level: every colouring in the input that passes the two-circle
rule is sent to decide(); the ones that fail it are listed in <prefix>_twocircle.json.

Usage: mk_sing.py <n> <in.json with "reps": [codes]> <nshards> <prefix>
Writes <prefix>_<k>.sing (k = 0..nshards-1) and <prefix>_twocircle.json.
"""
import sys, json, os
from col import decode, two_circle_ok

n, fin, nsh, prefix = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4]
reps = json.load(open(fin))['reps']
here = os.path.dirname(os.path.abspath(__file__))
fails = []
fs = [open('%s_%d.sing' % (prefix, k), 'w') for k in range(nsh)]
for f in fs:
    f.write('< "%s";\n' % os.path.join(here, 'decide.sing'))
cnt = 0
for i, x in enumerate(reps):
    c = decode(x, n)
    if not two_circle_ok(c, n):
        fails.append(i)
        continue
    fs[cnt % nsh].write('decide(%d, %d, intvec(%s));\n' % (i, n, ','.join(map(str, c))))
    cnt += 1
for f in fs:
    f.write('print("DONE");\nquit;\n')
    f.close()
json.dump({'n': n, 'input': len(reps), 'twocircle_fail_ids': fails}, open(prefix + '_twocircle.json', 'w'))
print('level', n, 'colourings', len(reps), 'fail the two-circle rule', len(fails), 'sent to Singular', cnt)
