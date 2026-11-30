"""F1 Gröbner pass: for each hexagon orbit rep, prune if <CM(15 quadruples)> : (prod s_i(1-s_i)(s_i-s_j) * prod heron(20 triangles))^inf = <1>.
Usage: f1_gb.py part nparts out.jsonl"""
import json, time, sys
from common import *
from gb import *
part, nparts, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
d = json.load(open('f1_reps.json'))
reps = d['reps'][part::nparts]
n = 6
P = pairs_of(n); idx = {pq: k for k, pq in enumerate(P)}
t0 = time.time(); stats = dict(total=0, cm_alone=0, sat_vals=0, sat_tri=0, surv=0)
fo = open(out, 'w')
for c in reps:
    stats['total'] += 1
    nv = max(c)
    F = cm_polys(n, c, idx)
    g = R.ideal(F).groebner_basis()
    if list(g) == [1]:
        stats['cm_alone'] += 1; continue
    g = R.ideal(list(g) + [T * sat_poly(nv) - 1]).groebner_basis()
    if list(g) == [1]:
        stats['sat_vals'] += 1; continue
    H = R(1)
    for h in tri_polys(n, c, idx):
        H *= h
    g2 = R.ideal(F + [T * sat_poly(nv) * H - 1]).groebner_basis()
    if list(g2) == [1]:
        stats['sat_tri'] += 1; continue
    stats['surv'] += 1
    J = R.ideal(list(g2)).elimination_ideal([T])
    dim = J.dimension() - 1  # ring has t as an extra (free) variable after elimination; unused s_i also count
    # (f1_real.py recomputes the dimension in Q[s1..s_nv]; this field is informational)
    fo.write(json.dumps({'col': c, 'nv': nv, 'dim': int(dim), 'J': [str(f) for f in J.gens()]}) + '\n'); fo.flush()
print('part', part, stats, 'time %.1f' % (time.time() - t0), flush=True)
