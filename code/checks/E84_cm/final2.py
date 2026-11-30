"""Second implementation, final step: solve the surviving colourings (Cayley-Menger + Rabinowitsch
ideal; t = 1/P(s) is determined by s), build every real planar realisation, and compare with the
known sets.

Known sets are rebuilt here with QQbar coordinates (not with ../e84/models.py): for n = 8 the 39 bases
of Branch B1, for n = 9 the four 9-point models.  Identification key: the colouring with colours
ranked by increasing value, brute-force canonical form under point relabellings only, plus the
values divided by the largest one (two point sets are similar iff the keys agree).

Usage: final2.py <survivors .json>
"""
import sys, json, itertools, time
from sage.all import QQ, QQbar, AA, sqrt, PolynomialRing
from bf import pair_list, pair_pos, canon
from cmtest import R, T, SV


def qq_sets(n):
    i = QQbar.zeta(4)
    s3 = QQbar(3).sqrt()
    w6 = QQbar.zeta(6)
    reg = lambda N: [QQbar.zeta(N) ** k for k in range(N)]
    lat = lambda pts: [QQbar(x) + QQbar(y) * w6 for (x, y) in pts]
    H7 = [(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    nine = {'T1': lat(H7 + [(1, 1), (-1, 2)]),
            'T2': lat([(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 2), (1, 1), (2, 0), (1, -1), (0, -1)]),
            'C': [a * QQbar.zeta(3) ** j for a in (QQbar(1), 1 + s3, -(2 + s3)) for j in range(3)],
            'R9': reg(9)}
    if n == 9:
        return list(nine.items())
    out = [('R8', reg(8)), ('R7+', reg(7) + [QQbar(0)]),
           ('Sq4', [QQbar(0), QQbar(1), 1 + i, i, QQbar(1) / 2 - s3 / 2 * i, 1 + s3 / 2 + i / 2,
                    QQbar(1) / 2 + (1 + s3 / 2) * i, -s3 / 2 + i / 2])]
    for name, P in nine.items():
        for d in range(9):
            out.append(('%s-%d' % (name, d), [P[j] for j in range(9) if j != d]))
    return out


def key_of_values(n, d):
    """d: dict pair -> AA squared distance (all pairs of n points)."""
    vals = sorted(set(d.values()))
    rank = {v: r for r, v in enumerate(vals)}
    col = tuple(rank[d[p]] for p in pair_list(n))
    return canon(col, n, colours=False), tuple(v / vals[-1] for v in vals)


def realise(n, d):
    """Points in R^2 with the squared distances d, or None.  p0 = 0, p1 on the positive x-axis."""
    a = d[(0, 1)].sqrt()
    P = [(AA(0), AA(0)), (a, AA(0))]
    ref = None
    for k in range(2, n):
        x = (d[(0, k)] + d[(0, 1)] - d[(1, k)]) / (2 * a)
        h = d[(0, k)] - x ** 2
        if h < 0:
            return None
        y = h.sqrt()
        if y != 0:
            if ref is None:
                ref = k
            else:
                xr, yr = P[ref]
                good = [s for s in (1, -1) if (xr - x) ** 2 + (yr - s * y) ** 2 == d[(ref, k)]]
                if len(good) != 1:
                    return None
                y = good[0] * y
        P.append((x, y))
    for (p, q) in pair_list(n):
        if (P[p][0] - P[q][0]) ** 2 + (P[p][1] - P[q][1]) ** 2 != d[(p, q)]:
            return None
    return P


def main():
    t0 = time.time()
    dat = json.load(open(sys.argv[1]))
    n = dat['n']
    PL = pair_list(n)
    known = []
    for name, P in qq_sets(n):
        d = {}
        for (p, q) in PL:
            z = P[p] - P[q]
            d[(p, q)] = AA((z * z.conjugate()).real())
        assert len(set(d.values())) == 4
        known.append((name, key_of_values(n, d)))
    classes = []
    for name, k in known:
        for cl in classes:
            if cl[0] == k:
                cl[1].append(name)
                break
        else:
            classes.append([k, [name]])
    print('%d known %d-point sets, %d similarity classes' % (len(known), n, len(classes)))
    found = []
    nsol = 0
    assert len(dat['reps']) == len(dat['gb'])
    for c, G in zip(dat['reps'], dat['gb'], strict=True):
        c = tuple(c)
        used = sorted(set(c))
        top = used[-1]
        # the Rabinowitsch variable t stays in the ring: each solution has t = 1/P(s) (one t per s)
        J = R.ideal([R(g) for g in G] + [SV[a] for a in range(4) if a not in used] + [SV[top] - 1])
        assert J.dimension() == 0, 'positive-dimensional survivor %s' % (c,)
        V = J.variety(QQbar)
        assert len(V) == J.radical().vector_space_dimension()
        hits = []
        for sol in V:
            nsol += 1
            val = {a: sol[SV[a]] for a in used}
            if any(v.imag() != 0 for v in val.values()):
                hits.append('non-real')
                continue
            val = {a: AA(v) for a, v in val.items()}
            if min(val.values()) <= 0 or len(set(val.values())) < len(used):
                hits.append('bad values')
                continue
            d = {p: val[c[k]] for k, p in enumerate(PL)}
            if realise(n, d) is None:
                hits.append('not planar-real')
                continue
            k = key_of_values(n, d)
            h = [cl[1][0] for cl in classes if cl[0] == k]
            hits.append(h[0] if h else 'UNKNOWN')
            found.append(k)
        print('survivor %s: %d solutions -> %s' % (''.join(map(str, c)), len(V), hits))
    fk = []
    for k in found:
        if k not in fk:
            fk.append(k)
    unknown = [k for k in fk if not any(cl[0] == k for cl in classes)]
    covered = sum(1 for cl in classes if cl[0] in fk)
    print('survivors %d, solutions %d, realisations %d, similarity classes %d, unknown %d, known classes covered %d of %d'
          % (len(dat['reps']), nsol, len(found), len(fk), len(unknown), covered, len(classes)))
    ok = not unknown and covered == len(classes)
    print('SECOND IMPLEMENTATION: E%d(4) %s; time %.0fs' % (n, 'AGREES WITH THE KNOWN LIST' if ok else 'DISAGREES',
                                                          time.time() - t0))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
