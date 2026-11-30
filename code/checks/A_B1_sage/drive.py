# drive.py -- Branch A (2-point extensions of the four 9-point 4-distance types) and
# Branch B1 (3-point extensions of the 39 8-point 4-distance bases).  Run: sage -python drive.py [A|B|both] (writes out/)
import sys, os, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage_ext import *

which = sys.argv[1] if len(sys.argv) > 1 else 'both'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
os.makedirs(OUT, exist_ok=True)


def log(f, *a):
    s = ' '.join(str(x) for x in a)
    print(s)
    f.write(s + '\n')
    f.flush()


def check_base(name, N, P, expect_k, f):
    assert len(set(P)) == len(P), name
    mv, keys = mult_vector(P)
    log(f, '  base %-22s |S|=%d  #dist=%d  mult(decr)=%s  d2(decr)=%s' % (name, len(P), len(keys), mv,
                                                                        [fmt(k) for k in keys]))
    assert len(keys) == expect_k, (name, len(keys))
    return mv, set(keys)


def run_ext(name, N, P, m, f, store):
    K, z, I = field(N)
    D = dist_set(P)
    t0 = time.time()
    cand, irr, st = candidates(P, D, K, I)
    exts = extensions(P, D, cand, m)
    log(f, '    %s: candidates=%d (no-new-value %d), irrational survivors=%d, stats=%s, %d-ext=%d  [%.1fs]' % (
        name, len(cand), sum(1 for v in cand.values() if not v), len(irr), st, m, len(exts), time.time() - t0))
    assert not irr, irr
    rows = []
    for X, o in exts:
        Q = list(P) + list(X)
        mv_inc, keys = mult_vector(Q, decreasing=False)
        assert len(Q) == 11 and len(set(Q)) == 11
        nsmall = sum(1 for c in mv_inc if c <= 11)
        cex = nsmall < 2
        cls = classify11(Q, N)
        rows.append((cls, mv_inc, cex, [fmt(x) for x in X], [fmt(k) for k in keys]))
        log(f, '      ext %s  mult(incr)=%s  d2(incr)=%s  counterexample=%s  class=%s' % (
            [fmt(x) for x in X], mv_inc, [fmt(k) for k in keys], cex, cls))
    store[name] = rows
    return rows


bases9 = build_bases()

if which in ('A', 'both'):
    f = open(os.path.join(OUT, 'branchA_sage.txt'), 'w')
    log(f, 'Branch A (Sage re-check): 2-point extensions of the 9-point 4-distance types keeping <= 5 distances')
    expect = {'T1': (4, 7, 9, 16), 'T2': (6, 6, 9, 15), 'C': (6, 6, 18, 6), 'R9': (9, 9, 9, 9)}
    store = {}
    for nm in ('T1', 'T2', 'C', 'R9'):
        N, P, lab = bases9[nm]
        mv, _ = check_base(nm, N, P, 4, f)
        assert mv == expect[nm], (nm, mv)
        run_ext(nm, N, P, 2, f, store)
    log(f, 'SUMMARY A:')
    for nm, rows in store.items():
        cls = {}
        for r in rows:
            cls[(r[0], r[1], r[2])] = cls.get((r[0], r[1], r[2]), 0) + 1
        log(f, '  %s: %d extension pairs; by (class, mult incr, counterexample): %s' % (nm, len(rows), cls))
    f.close()

if which in ('B', 'both'):
    f = open(os.path.join(OUT, 'branchB1_sage.txt'), 'w')
    log(f, 'Branch B1 (Sage re-check): 3-point extensions of the 39 8-point 4-distance bases keeping <= 5 distances')
    blist = []
    for nm, (N, P, lab) in sporadic8().items():
        blist.append((nm, N, P))
    for nm in ('T1', 'T2', 'C', 'R9'):
        N, P, lab = bases9[nm]
        for k in range(9):
            blist.append(('%s-del%s' % (nm, str(lab[k]).replace(' ', '')), N, P[:k] + P[k + 1:]))
    assert len(blist) == 39
    # similarity classes of the bases
    mvs = {}
    for nm, N, P in blist:
        mv, _ = check_base(nm, N, P, 4, f)
        mvs[nm] = mv
    classes = []  # list of (rep name, N, P, members)
    for nm, N, P in blist:
        placed = False
        for c in classes:
            if c[1] == N and mvs[c[0]] == mvs[nm] and similar(c[2], P):
                c[3].append(nm)
                placed = True
                break
        if not placed:
            classes.append([nm, N, P, [nm]])
    log(f, 'base similarity classes (within the same field; different fields => different chord-ratio fields, '
           'checked below): %d' % len(classes))
    for c in classes:
        log(f, '  class rep %-20s mult(decr)=%s  members=%s' % (c[0], mvs[c[0]], c[3]))
    # cross-field check: classes with equal mult vectors but different fields -> compare normalized d2 numerically
    for c1, c2 in itertools.combinations(classes, 2):
        if c1[1] != c2[1] and mvs[c1[0]] == mvs[c2[0]]:
            _, k1 = mult_vector(c1[2]); _, k2 = mult_vector(c2[2])
            r1 = [CIF(k / k1[0]).real() for k in k1]; r2 = [CIF(k / k2[0]).real() for k in k2]
            diff = any((a - b) > 0 or (a - b) < 0 for a, b in zip(r1, r2))
            log(f, '  cross-field pair %s / %s equal vectors; distance ratios certified different: %s' % (
                c1[0], c2[0], diff))
    store = {}
    for nm, N, P in blist:
        run_ext(nm, N, P, 3, f, store)
    log(f, 'SUMMARY B1 (per base):')
    tot = {}
    allrows = 0
    for nm, rows in store.items():
        cls = {}
        for r in rows:
            cls[r[0]] = cls.get(r[0], 0) + 1
            tot[r[0]] = tot.get(r[0], 0) + 1
        allrows += len(rows)
        cex = sum(1 for r in rows if r[2])
        log(f, '  %-20s %3d   %s   counterexamples=%d' % (nm, len(rows), cls, cex))
    log(f, 'TOTAL %d  by class %s' % (allrows, tot))
    f.close()
