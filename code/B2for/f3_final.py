"""Exact confirmation of Y8 survivors and F3 (complete A by 3 points, all distances in the 5-value set).
Usage: f3_final.py f2_surv.jsonl [more.jsonl ...]
For each 0-dim octagon survivor: AA solutions (recomputed exactly from the stored saturated ideal),
sound interval filter, then EXACT check (AA): coordinates p0=(0,0), p4=(1,0), x=(1+d0p-d4p)/2,
y=+-sqrt(d0p-x^2) (above for 1..3, below for 5..7), all 28 squared distances equal to the labelled values,
strict convex position (exact signs).  F3: every new point z has all 8 squared distances to Y8 in
V={s1..s4,1}; from (p0,p4): x=(1+u-v)/2, y=+-sqrt(u-x^2) (25 value pairs, 2 signs) -> sound interval
prefilter on the other 6 distances -> exact check.  Then all 3-subsets of candidates with pairwise
squared distances in V (exact) -> 11-point sets -> exact multiplicity vector -> counterexample test.
"""
import json, sys, time, itertools
from sage.all import PolynomialRing, QQ, AA, RealIntervalField
from common import *
from realize import realize_check, RIF
n = 8
P = pairs_of(n); idx = {pq: k for k, pq in enumerate(P)}

def exact_points(c, sv):
    def d(a, b):
        l = c[idx[(min(a, b), max(a, b))]]
        return AA(1) if l == 0 else sv[l - 1]
    pts = {0: (AA(0), AA(0)), 4: (AA(1), AA(0))}
    for p in range(n):
        if p in (0, 4):
            continue
        x = (1 + d(0, p) - d(4, p)) / 2
        y2 = d(0, p) - x * x
        if y2 <= 0:
            return None, 'y2<=0'
        y = y2.sqrt()
        pts[p] = (x, y if p < 4 else -y)
    for a in range(n):
        for b in range(a + 1, n):
            (xa, ya), (xb, yb) = pts[a], pts[b]
            if (xa - xb) ** 2 + (ya - yb) ** 2 != d(a, b):
                return None, 'dist %d-%d' % (a, b)
    for i in range(n):
        (x0, y0), (x1, y1) = pts[i], pts[(i + 1) % n]
        for j in range(n):
            if j in (i, (i + 1) % n):
                continue
            x2, y2_ = pts[j]
            if (x1 - x0) * (y2_ - y0) - (y1 - y0) * (x2 - x0) >= 0:
                return None, 'convexity'
    return [pts[i] for i in range(n)], 'ok'

def sq(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2

def f3(pts, sv):
    V = list(sv) + [AA(1)]
    Vi = [RIF(v) for v in V]
    ptsi = [(RIF(x), RIF(y)) for x, y in pts]
    cands = []
    for u in V:
        for v in V:
            x = (1 + u - v) / 2
            y2 = u - x * x
            if y2 < 0:
                continue
            ys = [AA(0)] if y2 == 0 else [y2.sqrt(), -y2.sqrt()]
            for y in ys:
                z = (x, y)
                zi = (RIF(x), RIF(y))
                ok = True
                for q in ptsi:
                    dd = (zi[0] - q[0]) ** 2 + (zi[1] - q[1]) ** 2
                    if not any(dd.overlaps(w) for w in Vi):
                        ok = False; break
                if not ok:
                    continue
                if any(z == q for q in pts):
                    continue
                if all(sq(z, q) in V for q in pts):
                    if not any(z == w for w in cands):
                        cands.append(z)
    m = len(cands)
    comp = {}
    for i, j in itertools.combinations(range(m), 2):
        comp[(i, j)] = sq(cands[i], cands[j]) in V
    sets = []
    for i, j, k in itertools.combinations(range(m), 3):
        if comp[(i, j)] and comp[(i, k)] and comp[(j, k)]:
            sets.append((i, j, k))
    res = []
    for (i, j, k) in sets:
        A = list(pts) + [cands[i], cands[j], cands[k]]
        mult = [0] * len(V)
        for a, b in itertools.combinations(range(11), 2):
            mult[V.index(sq(A[a], A[b]))] += 1
        # D-graph of A
        dp = [(a, b) for a, b in itertools.combinations(range(11), 2) if sq(A[a], A[b]) == 1]
        rare = sum(1 for x in mult if x <= 11)
        res.append({'mult(s1..s4,D)': mult, 'counterexample': rare < 2, 'mD': mult[-1], 'Dpairs': dp})
    return cands, res

if __name__ == '__main__':
    t0 = time.time()
    total_y8 = 0
    for fn in sys.argv[1:]:
        for line in open(fn):
            r = json.loads(line)
            if r['dim'] != 0:
                print('POSITIVE-DIMENSIONAL OCTAGON SURVIVOR (not handled here)', r['col'], flush=True)
                sys.exit(3)
            if not r.get('sols'):
                continue
            c = r['col']; nv = r['nv']
            Rv = PolynomialRing(QQ, ['s%d' % (i + 1) for i in range(nv)], order='lex')
            J = Rv.ideal([Rv(f) for f in r['J']])
            for sol in J.variety(AA):
                sv = [sol[Rv.gen(i)] for i in range(nv)]
                ok, _ = realize_check(n, c, idx, sv)
                if not ok:
                    continue
                pts, why = exact_points(c, sv)
                if pts is None:
                    print('interval-pass but exact-fail', c, why); continue
                total_y8 += 1
                mins = [str(x.minpoly()) for x in sv]
                print('Y8 #%d col=%s nv=%d values=%s minpolys=%s' % (total_y8, c, nv, [float(x) for x in sv], mins), flush=True)
                cands, res = f3(pts, sv)
                print('   F3: candidate points %d, 11-point sets %d' % (len(cands), len(res)), flush=True)
                for x in res:
                    print('   11-set', x, flush=True)
    print('TOTAL exact Y8 (labelled solutions):', total_y8, 'time %.1f' % (time.time() - t0))
