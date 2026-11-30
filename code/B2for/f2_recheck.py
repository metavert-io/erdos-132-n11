"""Re-verify octagon prune decisions (f2_gb.py) with slimgb and order t>s4>s3>s2>s1 (degrevlex).
Usage: f2_recheck.py octreps.json surv1.jsonl [surv2.jsonl ...]"""
import json, time, sys
from sage.all import PolynomialRing, QQ
from common import *
import gb as G
reps = json.load(open(sys.argv[1]))
surv = set(tuple(json.loads(l)['col']) for f in sys.argv[2:] for l in open(f))
n = 8; P = pairs_of(n); idx = {pq: k for k, pq in enumerate(P)}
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
    g = R2.ideal(F).groebner_basis(algorithm='libsingular:slimgb')
    pr = list(g) == [1]
    if not pr:
        g = R2.ideal(list(g) + [t2 * sat2(nv) - 1]).groebner_basis(algorithm='libsingular:slimgb')
        pr = list(g) == [1]
    if not pr:
        Hh = R2(1)
        for h in G.tri_polys(n, c, idx):
            Hh *= phi(h)
        g = R2.ideal(F + [t2 * sat2(nv) * Hh - 1]).groebner_basis(algorithm='libsingular:slimgb')
        pr = list(g) == [1]
    st['pruned' if pr else 'kept'] += 1
    if pr == (tuple(c) in surv):
        st['mismatch'] += 1
        print('MISMATCH', c, flush=True)
print(st, 'time %.1f' % (time.time() - t0), flush=True)
