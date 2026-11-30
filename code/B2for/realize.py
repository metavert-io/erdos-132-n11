"""Sound realisation filter for a polygon colouring with explicit (AA) values.
Polygon 0..n-1 convex cyclic order, diameters (i, i+n/2).  Place p0 = (0,0), p_{n/2} = (1,0); point p
gets x = (1 + d(0,p) - d(h,p))/2, y = +sqrt(d(0,p) - x^2) for 0 < p < n/2, -sqrt(...) for p > n/2
(WLOG orientation).  All tests use interval arithmetic; we REJECT only on a certified violation, so the
filter is conservative (sound for pruning).  'exact' check (optional) uses AA equalities.
"""
from sage.all import RealIntervalField, AA, QQbar, sqrt as ssqrt
RIF = RealIntervalField(400)

def val_of(l, svals):
    return 1 if l == 0 else svals[l - 1]

def realize_check(n, col, idx, svals, prec_field=RIF):
    h = n // 2
    def d(a, b):
        return val_of(col[idx[(min(a, b), max(a, b))]], svals)
    sv = [prec_field(x) for x in svals]
    def di(a, b):
        l = col[idx[(min(a, b), max(a, b))]]
        return prec_field(1) if l == 0 else sv[l - 1]
    # values in (0,1)
    for x in sv:
        if x <= 0 or x >= 1:
            return False, 'value out of (0,1)'
    pts = {0: (prec_field(0), prec_field(0)), h: (prec_field(1), prec_field(0))}
    for p in range(n):
        if p in (0, h):
            continue
        x = (1 + di(0, p) - di(h, p)) / 2
        y2 = di(0, p) - x * x
        if y2 < 0:
            return False, 'no real point %d' % p
        if y2.contains_zero():
            r = prec_field(y2.upper()).sqrt()  # interval sqrt: encloses sqrt(y2.upper())
            y = prec_field(0).union(r).union(-r)
            y = abs(y) if p < h else -abs(y)
        else:
            y = y2.sqrt() if p < h else -y2.sqrt()
        pts[p] = (x, y)
    for a in range(n):
        for b in range(a + 1, n):
            (xa, ya), (xb, yb) = pts[a], pts[b]
            dd = (xa - xb) ** 2 + (ya - yb) ** 2
            if not dd.overlaps(di(a, b)):
                return False, 'distance mismatch %d-%d' % (a, b)
    # strict convexity in cyclic order (counterclockwise orientation chosen by y signs?)
    # orientation: a1=(0,0), points 1..h-1 above (y>0), b1=(1,0), then below: order 0,1,..,h-1,h,..n-1 is
    # clockwise? going 0 -> 1 (above) -> ... -> h=(1,0) -> below -> back: that's clockwise.
    for i in range(n):
        (x0, y0), (x1, y1), (x2, y2) = pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
        o = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
        if o > 0:
            return False, 'not convex at %d' % i
    # full convex position: every point strictly on the right of every edge (i,i+1)
    for i in range(n):
        (x0, y0), (x1, y1) = pts[i], pts[(i + 1) % n]
        for j in range(n):
            if j in (i, (i + 1) % n):
                continue
            x2, y2 = pts[j]
            o = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
            if o > 0:
                return False, 'not convex position %d %d' % (i, j)
    return True, pts
