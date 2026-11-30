"""Final step (n = 8, and n = 9 as a cross-check): solve every surviving n-point colouring exactly and
list its planar realisations.

For each survivor (all are zero-dimensional) the saturated ideal printed by decide.sing is recomputed
from scratch in Sage (3x3 minors of the Gram matrix, saturated by the same polynomials) and must be
equal to it; it is then solved over QQbar (with s_(colour of (0,1)) = 1 and unused colour variables
set to 0).  A solution is a planar
realisation iff its values are real, positive and distinct and the points can be placed in R^2:
p0 = (0,0), p1 = (1,0), x_k = (d0k + d01 - d1k)/2, y_k = +-sqrt(d0k - x_k^2) (needs d0k - x_k^2 >= 0;
the first nonzero y is taken positive, every later sign is the unique one matching a pair with that
point), and then all n(n-1)/2 squared distances are re-checked exactly (AA arithmetic).  The number of
solutions found is checked against the vector-space dimension of the radical of the ideal.

Each realisation is identified by its value-ranked colouring (colours renamed 0..3 by increasing value)
up to point relabelling (canon_points) together with its values divided by the largest one.  Two
n-point sets have the same key iff they are similar (same distance matrix after relabelling and
scaling).  The same key is computed for the known sets (exact cyclotomic coordinates): for n = 8 the
39 bases of Branch B1, for n = 9 the four 9-point models of Branch A.

Usage: final.py L8_surv.json   (or L9_surv.json)
"""
import sys, json, itertools, time
from sage.all import QQ, QQbar, AA, PolynomialRing, matrix
from col import decode, pairs, pidx, canon_points, canon_refined
import models as MO

n = None
PR = None
R = PolynomialRing(QQ, 's0,s1,s2,s3', order='degrevlex')
S = R.gens()


def sage_ideal(c):
    """The ideal of decide.sing, recomputed in Sage: all 3x3 minors of the Gram matrix about point 0
    (colour of (0,1) -> 1), saturated by s_a, s_a - 1 and s_a - s_b for the other used colours."""
    c01 = c[0]
    val = lambda a: R(1) if a == c01 else S[a]
    d = lambda i, j: val(c[pidx(i, j)])
    G = matrix(R, n - 1, n - 1, lambda p, q: d(0, p + 1) if p == q
               else (d(0, p + 1) + d(0, q + 1) - d(p + 1, q + 1)) / 2)
    I = R.ideal(G.minors(3))
    free = [a for a in sorted(set(c)) if a != c01]
    facs = []
    for i, a in enumerate(free):
        facs += [S[a], S[a] - 1] + [S[a] - S[b] for b in free[i + 1:]]
    for f in facs:
        I = I.saturation(R.ideal(f))[0]
    return I


def realise(c, val):
    d = lambda i, j: val[c[pidx(i, j)]]
    r = d(0, 1)
    assert r == 1
    X, Y = [AA(0), AA(1)], [AA(0), AA(0)]
    ref = None
    for k in range(2, n):
        x = (d(0, k) + d(0, 1) - d(1, k)) / 2
        y2 = d(0, k) - x * x
        if y2 < 0:
            return None, 'y^2 < 0 at point %d' % k
        if y2 == 0:
            y = AA(0)
        elif ref is None:
            y = y2.sqrt()
            ref = k
        else:
            ys = y2.sqrt()
            ok = [s * ys for s in (1, -1) if (X[ref] - x) ** 2 + (Y[ref] - s * ys) ** 2 == d(ref, k)]
            if len(ok) != 1:
                return None, 'no consistent sign at point %d' % k
            y = ok[0]
        X.append(x)
        Y.append(y)
    for (i, j) in PR:
        if (X[i] - X[j]) ** 2 + (Y[i] - Y[j]) ** 2 != d(i, j):
            return None, 'distance (%d,%d) not matched' % (i, j)
    return list(zip(X, Y)), 'ok'


def key_from(c, val):
    """value-ranked colouring up to point relabelling, and the values divided by the largest."""
    used = sorted(set(c), key=lambda a: val[a])
    rk = {a: i for i, a in enumerate(used)}
    rc = [rk[a] for a in c]
    top = val[used[-1]]
    return canon_points(rc, n), tuple(val[a] / top for a in used)


def known_sets(n):
    if n == 8:
        return MO.bases39()
    if n == 9:
        return [(name, K, P) for name, (K, P) in MO.nine_point_models().items()]
    raise ValueError(n)


def main():
    global n, PR
    t0 = time.time()
    d = json.load(open(sys.argv[1]))
    n = d['n']
    PR = pairs(n)
    known = known_sets(n)
    # keys of the known sets
    base_keys = []
    for name, K, P in known:
        lab, vals = MO.dist_labels(P)
        assert len(vals) == 4
        c = [lab[i][j] for (i, j) in PR]
        top = vals[-1]
        base_keys.append((name, (canon_points(c, n), tuple(v / top for v in vals))))
    classes = []
    for name, k in base_keys:
        for cl in classes:
            if cl[0] == k:
                cl[1].append(name)
                break
        else:
            classes.append([k, [name]])
    print('the %d known %d-point sets fall into %d similarity classes:' % (len(known), n, len(classes)))
    for k, names in classes:
        print('   ', ' '.join(names))
    found = []
    nsol = nreal = 0
    assert len(d['reps']) == len(d['dim']) == len(d['ideal'])
    for idx, (x, dim, gens) in enumerate(zip(d['reps'], d['dim'], d['ideal'], strict=True)):
        c = decode(x, n)
        assert canon_refined(c, n) == x
        assert dim == 0, 'positive-dimensional survivor'
        used = sorted(set(c))
        c01 = c[0]
        extra = [S[c01] - 1] + [S[a] for a in range(4) if a not in used]
        Isg = R.ideal([R(g) for g in gens.split(',')])
        assert sage_ideal(c) == Isg, 'Singular and Sage ideals differ'
        I = Isg + R.ideal(extra)
        assert I.dimension() == 0
        V = I.variety(QQbar)
        assert len(V) == I.radical().vector_space_dimension(), 'solution count'
        mults = tuple(sorted(c.count(a) for a in used))
        print('survivor %d: colours %d, class sizes %s, ideal equal to Sage\'s recomputation, %d complex solutions'
              % (idx, len(used), mults, len(V)))
        for sol in V:
            nsol += 1
            vq = {a: sol[S[a]] for a in used}
            why = None
            if any(v.imag() != 0 for v in vq.values()):
                why = 'non-real value'
            else:
                val = {a: AA(v) for a, v in vq.items()}
                if any(v <= 0 for v in val.values()):
                    why = 'value <= 0'
                elif len(set(val.values())) != len(used):
                    why = 'equal values'
            if why is None:
                pts, why = realise(c, val)
            if why != 'ok':
                print('    solution %s: rejected (%s)' % ({a: str(vq[a]) for a in used}, why))
                continue
            nreal += 1
            k = key_from(c, val)
            hit = [cl[1] for cl in classes if cl[0] == k]
            mv = tuple(c.count(a) for a in sorted(used, key=lambda a: val[a]))
            print('    REALISED: values %s, multiplicities by increasing distance %s -> %s'
                  % ([str(val[a] / val[max(used, key=lambda a: val[a])]) for a in sorted(used, key=lambda a: val[a])],
                     mv, ('class of ' + ' '.join(hit[0])) if hit else 'NOT A KNOWN CLASS'))
            found.append((k, idx, hit[0] if hit else None))
    keys = []
    for k, idx, h in found:
        if k not in keys:
            keys.append(k)
    unknown = [f for f in found if f[2] is None]
    covered = sum(1 for cl in classes if any(f[0] == cl[0] for f in found))
    print('TOTAL survivors %d, complex solutions %d, planar realisations %d, distinct similarity classes %d'
          % (len(d['reps']), nsol, nreal, len(keys)))
    print('realisations not similar to a base: %d; base classes realised: %d of %d'
          % (len(unknown), covered, len(classes)))
    ok = not unknown and covered == len(classes) and len(keys) == len(classes)
    expect = {8: 15, 9: 4}[n]
    ok = ok and len(classes) == expect
    print('E%d(4) CLASSIFICATION %s; time %.1fs' % (n, ('MATCHES THE %d KNOWN SETS (%d CLASSES)' % (len(known), expect))
                                                    if ok else 'DISAGREES', time.time() - t0))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
