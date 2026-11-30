"""Re-verify the F1 prune decisions with a different algorithm (Singular slimgb) and a different
variable order (t > s4 > s3 > s2 > s1, degrevlex).  Same three stages as f1_gb.py.  Reports every rep
whose decision differs from the original run (originally survived <=> not in pruned set).
Usage: f1_recheck.py part nparts"""
import json, time, sys, glob
from sage.all import PolynomialRing, QQ
from common import *
import gb as G
part, nparts = int(sys.argv[1]), int(sys.argv[2])
d = json.load(open('f1_reps.json'))
reps = d['reps'][part::nparts]
surv = set(tuple(json.loads(l)['col']) for f in glob.glob('f1_surv_[0-9].jsonl') for l in open(f))
n = 6; P = pairs_of(n); idx = {pq: k for k, pq in enumerate(P)}
R2 = PolynomialRing(QQ, 't,s4,s3,s2,s1', order='degrevlex')
phi = G.R.hom([R2(str(v)) for v in G.R.gens()], R2)
t2 = R2('t')
def sat2(nv):
    S = [R2('s%d' % (i + 1)) for i in range(4)]
    p = R2(1)
    for i in range(nv):
        p *= S[i] * (1 - S[i])
        for j in range(i):
            p *= (S[i] - S[j])
    return p
t0 = time.time(); st = dict(total=0, pruned=0, kept=0, mismatch=0)
for c in reps:
    st['total'] += 1
    nv = max(c)
    F = [phi(f) for f in G.cm_polys(n, c, idx)]
    pr = False
    g = R2.ideal(F).groebner_basis(algorithm='libsingular:slimgb')
    if list(g) == [1]:
        pr = True
    else:
        g = R2.ideal(list(g) + [t2 * sat2(nv) - 1]).groebner_basis(algorithm='libsingular:slimgb')
        if list(g) == [1]:
            pr = True
        else:
            Hh = R2(1)
            for h in G.tri_polys(n, c, idx):
                Hh *= phi(h)
            g = R2.ideal(F + [t2 * sat2(nv) * Hh - 1]).groebner_basis(algorithm='libsingular:slimgb')
            pr = (list(g) == [1])
    st['pruned' if pr else 'kept'] += 1
    if pr == (tuple(c) in surv):
        st['mismatch'] += 1
        print('MISMATCH', c, 'recheck pruned' if pr else 'recheck kept', flush=True)
print('part', part, st, 'time %.1f' % (time.time() - t0), flush=True)
