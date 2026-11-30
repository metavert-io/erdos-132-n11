"""Third decision check with a Groebner engine independent of Singular: FLINT's Buchberger algorithm
(python-flint, fmpz_mpoly_vec.buchberger_naive, integer coefficients).

Every level-6 orbit (e6_orbits.json) and every candidate of levels 7, 8, 9 (e7/e8/e9_surv.json, field
"candidates") is decided again from the Cayley-Menger determinants of all 4-point subsets (expanded
here in plain Python; zero and repeated ones dropped), with the SMALLEST used colour scaled to 1 (a
third normalisation) and one Rabinowitsch variable: t * prod s_a (s_a - 1) * prod (s_a - s_b) - 1.
A colouring counts as rejected by FLINT only if the basis it computes contains a nonzero integer
constant c: every element of the basis lies in the ideal, so c is in the ideal and the ideal is <1>
over Q.  Required: every colouring rejected by the Singular-based tests (cmtest.py) is rejected here
too, and no survivor is.  The computation is bounded by limits; a rejection not confirmed within them
would be reported (none is expected).

Needs a Python with python-flint (not Sage).
Usage: flint_check.py run <k> <K>    -> F_<k>.json  (part k of K)
       flint_check.py summary <K>
"""
import sys, json, itertools, time
import flint

CTX = flint.fmpz_mpoly_ctx.get(('t', 's0', 's1', 's2', 's3'), 'degrevlex')
T, S0, S1, S2, S3 = CTX.gens()
S = [S0, S1, S2, S3]
LIMITS = (5000, 50000, 8192)


def pair_list(n):
    return [(a, b) for b in range(1, n) for a in range(b)]


def pmul(p, q):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            k = tuple(i + j for i, j in zip(a, b))
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v != 0}


def padd(p, q, sign=1):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + sign * v
    return {k: v for k, v in out.items() if v != 0}


def pdet(M):
    """Determinant of a square matrix of polynomials (dicts exponent tuple -> int), Laplace expansion."""
    if len(M) == 1:
        return M[0][0]
    out = {}
    for j in range(len(M)):
        if not M[0][j]:
            continue
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        out = padd(out, pmul(M[0][j], pdet(minor)), 1 if j % 2 == 0 else -1)
    return out


def system(c, n):
    pos = {p: k for k, p in enumerate(pair_list(n))}
    used = sorted(set(c))
    low = used[0]
    const = lambda v: {(0, 0, 0, 0): v} if v else {}
    var = lambda a: const(1) if a == low else {tuple(1 if i == a else 0 for i in range(4)): 1}
    d = lambda i, j: var(c[pos[(min(i, j), max(i, j))]])
    seen, gens = set(), []
    for a, b, e, f in itertools.combinations(range(n), 4):
        M = [[const(0), const(1), const(1), const(1), const(1)],
             [const(1), const(0), d(a, b), d(a, e), d(a, f)],
             [const(1), d(a, b), const(0), d(b, e), d(b, f)],
             [const(1), d(a, e), d(b, e), const(0), d(e, f)],
             [const(1), d(a, f), d(b, f), d(e, f), const(0)]]
        D = pdet(M)
        key = tuple(sorted(D.items()))
        if D and key not in seen:
            seen.add(key)
            gens.append(CTX.from_dict({(0,) + k: v for k, v in D.items()}))
    free = [a for a in used if a != low]
    P = CTX.from_dict({(0, 0, 0, 0, 0): 1})
    for a in free:
        P = P * S[a] * (S[a] - 1)
    for a, b in itertools.combinations(free, 2):
        P = P * (S[a] - S[b])
    gens.append(T * P - 1)
    return gens


def decide(c, n):
    G, done = flint.fmpz_mpoly_vec(system(c, n), CTX).buchberger_naive(limits=LIMITS)
    return any(g.is_constant() and not g.is_zero() for g in G), bool(done)


def items():
    out = [(6, i, tuple(c)) for i, c in enumerate(json.load(open('e6_orbits.json')))]
    for n in (7, 8, 9):
        out += [(n, i, tuple(c)) for i, c in enumerate(json.load(open('e%d_surv.json' % n))['candidates'])]
    return out


def main():
    mode = sys.argv[1]
    if mode == 'run':
        k, K = int(sys.argv[2]), int(sys.argv[3])
        t0 = time.time()
        rows = []
        for t, (n, i, c) in enumerate(items()):
            if t % K == k:
                pr, done = decide(c, n)
                rows.append([n, i, pr, done])
        json.dump({'k': k, 'K': K, 'rows': rows}, open('F_%d.json' % k, 'w'))
        print('part %d of %d: %d decided, time %.0fs' % (k, K, len(rows), time.time() - t0))
        return
    K = int(sys.argv[2])
    its = items()
    dec = {}
    for k in range(K):
        d = json.load(open('F_%d.json' % k))
        assert d['k'] == k and d['K'] == K
        for n, i, pr, done in d['rows']:
            assert (n, i) not in dec
            dec[(n, i)] = (pr, done)
    assert set(dec) == {(n, i) for n, i, c in its}, 'not every colouring decided'
    ok = True
    orbits = json.load(open('e6_orbits.json'))
    levels = [(6, [tuple(c) for c in orbits], {tuple(c) for c in json.load(open('e6_surv.json'))['reps']})]
    for n in (7, 8, 9):
        d = json.load(open('e%d_surv.json' % n))
        levels.append((n, [tuple(c) for c in d['candidates']], {tuple(c) for c in d['reps']}))
    for n, cand, surv in levels:
        rej = [i for i, c in enumerate(cand) if c not in surv]
        conf = sum(1 for i in rej if dec[(n, i)][0])
        bad = sum(1 for i, c in enumerate(cand) if c in surv and dec[(n, i)][0])
        print('level %d: %d colourings; %d rejected by the Singular-based tests, %d of them confirmed by FLINT '
              '(nonzero constant in the ideal); survivors with a constant: %d' % (n, len(cand), len(rej), conf, bad))
        ok &= conf == len(rej) and bad == 0
    print('FLINT CONFIRMS EVERY REJECTION: %s' % ok)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
