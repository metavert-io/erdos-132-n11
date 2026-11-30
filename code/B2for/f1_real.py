"""Post-process F1 survivors: dim (corrected for unused variables); 0-dim -> AA solutions -> sound realisation filter.
Usage: f1_real.py out.json"""
import json, sys, time, glob
from sage.all import PolynomialRing, QQ, AA
from common import *
from realize import realize_check
n = 6
P = pairs_of(n); idx = {pq: k for k, pq in enumerate(P)}
rows = []
for fn in sorted(glob.glob('f1_surv_[0-9]*.jsonl')):
    rows += [json.loads(l) for l in open(fn)]
t0 = time.time()
keep = []; info = {'0dim_real': 0, '0dim_none': 0, 'posdim': 0, 'total': len(rows)}
details = []
for r in rows:
    nv = r['nv']
    Rv = PolynomialRing(QQ, ['s%d' % (i + 1) for i in range(nv)] + ['t'][:0], order='lex')
    gens = [Rv(f.replace('t', '0')) if 't' in f else Rv(f) for f in r['J']]
    J = Rv.ideal(gens)
    dim = J.dimension()
    if dim > 0:
        info['posdim'] += 1
        keep.append(r['col'])
        details.append({'col': r['col'], 'dim': int(dim), 'J': [str(g) for g in J.gens()]})
        continue
    V = J.variety(AA)
    good = []
    for sol in V:
        sv = [sol[Rv.gen(i)] for i in range(nv)]
        ok, why = realize_check(n, r['col'], idx, sv)
        if ok:
            good.append([str(x) for x in sv])
    if good:
        info['0dim_real'] += 1
        keep.append(r['col'])
        details.append({'col': r['col'], 'dim': 0, 'sols': good})
    else:
        info['0dim_none'] += 1
print(info, 'time %.1f' % (time.time() - t0))
json.dump(keep, open(sys.argv[1], 'w'))
json.dump(details, open(sys.argv[1].replace('.json', '_details.json'), 'w'), indent=0)
