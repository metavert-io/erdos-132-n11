"""F2 Gröbner pass on octagon colourings: prune if <CM(70 quadruples)> saturated by
prod s_i(1-s_i)(s_i-s_j) and by the Heron polynomials of all 56 triangles is <1>.
Survivors: dimension; 0-dim -> AA solutions -> sound interval realisation filter (realize.py).
Usage: f2_gb.py in.json part nparts out.jsonl"""
import json, time, sys
from sage.all import PolynomialRing, QQ, AA
from common import *
from gb import *
from realize import realize_check
inp, part, nparts, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
reps = json.load(open(inp))[part::nparts]
n = 8
P = pairs_of(n); idx = {pq: k for k, pq in enumerate(P)}
t0 = time.time(); stats = dict(total=0, cm_alone=0, sat_vals=0, sat_tri=0, surv=0, posdim=0, zd_real=0, zd_none=0)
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
    Rv = PolynomialRing(QQ, ['s%d' % (i + 1) for i in range(nv)], order='lex')
    Jv = Rv.ideal([Rv(str(f)) for f in J.gens()])
    dim = Jv.dimension()
    rec = {'col': list(c), 'nv': nv, 'dim': int(dim), 'J': [str(f) for f in Jv.gens()]}
    if dim > 0:
        stats['posdim'] += 1
    else:
        sols = []
        for sol in Jv.variety(AA):
            sv = [sol[Rv.gen(i)] for i in range(nv)]
            ok, why = realize_check(n, c, idx, sv)
            if ok:
                sols.append([str(x) for x in sv])
        rec['sols'] = sols
        stats['zd_real' if sols else 'zd_none'] += 1
    fo.write(json.dumps(rec) + '\n'); fo.flush()
print('part', part, stats, 'time %.1f' % (time.time() - t0), flush=True)
