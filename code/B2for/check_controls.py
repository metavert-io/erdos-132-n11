"""Check that control octagons' sub-hexagons are among F1 reps / survivors, and the octagons pass the
octagon filters.  Usage: check_controls.py [survivors.json] [octreps.json]"""
import sys, json
from common import *
from controls import controls
f1 = json.load(open('f1_reps.json'))
order6 = f1['order']; reps = set(tuple(c) for c in f1['reps'])
P6 = pairs_of(6); idx6 = {pq: k for k, pq in enumerate(P6)}; G6 = dihedral(6)
P8 = pairs_of(8); idx8 = {pq: k for k, pq in enumerate(P8)}; G8 = dihedral(8)
surv = set(tuple(c) for c in json.load(open(sys.argv[1]))) if len(sys.argv) > 1 else None
octs = set(tuple(c) for c in json.load(open(sys.argv[2]))) if len(sys.argv) > 2 else None
def i8(a, b):
    return idx8[(min(a, b), max(a, b))]
cons8 = two_circle_constraints(8)
for name, lst in controls().items():
    for item in lst:
        col = item[1] if isinstance(item, tuple) and len(item) == 2 and isinstance(item[0], tuple) else item
        res = []
        for k in range(4):
            pts = [x for x in range(8) if x not in (k, k + 4)]
            sub = tuple(col[i8(pts[a], pts[b])] for (a, b) in P6)
            cs = canon(sub, 6, G6, idx6, order6)
            res.append((cs in reps, (cs in surv) if surv is not None else None))
        tc = all(not (col[x] == col[z] and col[y] == col[w]) for (x, y, z, w) in cons8)
        dp = [P8[k] for k, v in enumerate(col) if v == 0]
        oc = canon(tuple(col), 8, G8, idx8, list(range(28)))
        print(name, item[0] if name == 'R11-3' else '', 'sub-hex in reps/surv:', res, 'twocircle', tc,
              'dgraph', dgraph_ok(8, dp), 'nvals', len(set(col) - {0}),
              'in octreps' if octs is not None and oc in octs else ('NOT in octreps' if octs is not None else ''))
