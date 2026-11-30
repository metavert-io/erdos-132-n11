import sys, time
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hept import *
from sage.all import CC
B = int(sys.argv[1]); kmax = int(sys.argv[2])
reps = classes(4)
print('classes with <=4 blocks:', len(reps), ' by k:', {k: sum(1 for l in reps if max(l)+1 == k) for k in range(1,5)})
# Burnside cross-check of orbit count
from itertools import product
tot = 0
labs = rgs(7, 4)
for s_ in range(7):
    for refl in (False, True):
        fixed = 0
        for lab in labs:
            new = [None]*7
            for i in range(7):
                g = ((-i) if refl else i) + s_
                new[g % 7] = lab[i]
            if canon(new) == lab: fixed += 1
        tot += fixed
print('Burnside orbit count:', tot/14, ' total partitions:', len(labs))
sys.stdout.flush()
sel = [l for l in reps if max(l)+1 <= kmax]
if len(sys.argv) > 3:
    sel = [sel[int(i)] for i in sys.argv[3].split(',')]
allres = []
t0 = time.time()
for idx, lab in enumerate(sel):
    t1 = time.time()
    R, xs, base, side, diag = model(lab)
    I0 = R.ideal(base)
    d0 = -1 if is_unit_ideal(I0) else I0.dimension()
    leaves, nodes = search(lab, B, None)
    out = []
    for labels, I in leaves:
        d, sols = analyse_leaf(lab, I, R, xs, side, diag, B)
        if d > 0:
            out.append(('POSDIM', labels, d))
            continue
        for kind, uv, data in sols:
            if kind == 'torus':
                vals, distinct = data
                if len(distinct) <= B:
                    out.append(('VALID', labels, uv, len(distinct), [v.real().n(digits=12) for v in distinct], [v.real().n(digits=12) for v in vals]))
                else:
                    out.append(('torus_exceeds',))
            else:
                out.append((kind,))
    nvalid = [o for o in out if o[0] == 'VALID']
    nposd = [o for o in out if o[0] == 'POSDIM']
    noff = sum(1 for o in out if o[0] != 'VALID' and o[0] != 'POSDIM')
    print('[%d] lab=%s k=%d dimV_P=%d nodes=%d leaves=%d valid=%d posdim=%d offtorus/outofrange=%d  %.1fs' % (idx, lab, len(xs), d0, nodes, len(leaves), len(nvalid), len(nposd), noff, time.time()-t1))
    seenv = []
    for o in nvalid:
        key = tuple(str(v.n(digits=15)) for v in o[2])
        if key in seenv: continue
        seenv.append(key)
        print('   VALID angles/pi=', [ (v.arg()/QQbar(3.141592653589793)).n(digits=10) if False else float(CC(v).arg())/3.141592653589793 for v in o[2]], ' #distinct=', o[3], ' distinct sq values=', o[4], ' minpolys=', sorted({str(v.minpoly()) for v in o[2]}))
    for o in nposd:
        print('   POSDIM leaf labels=', o[1], ' dim=', o[2])
    sys.stdout.flush()
import hept
print('leaf variety counts checked against vdim(radical):', hept.COUNTCHK[0])
print('total %.1fs' % (time.time()-t0))
