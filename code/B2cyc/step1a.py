"""Step 1, second method (assignment search) for B2-cyc.  Uses the Case / handle_points / process machinery
of step1u.py.  For a partition P with k blocks and distinct walk-edge block pairs e_1..e_h, at a valid point
with <= 4 values, every diagonal value T_e equals a side value S_j or one of <= 4-k new values; enumerate
these assignments (new classes in canonical order) depth-first.  At each node J = <prod u + 1> + assignment
equations (numerators); prune if J = <1>; if dim J = 0, take all points of J + <closure, conj closure>
and test them exactly (this covers every completion of the assignment); at a leaf with dim J > 0, take the
minimal primes of J + closure: 0-dim ones are tested, positive-dimensional ones are reported as FAMILY.
"""
import sys, time, itertools, json
sys.argv = [sys.argv[0]] + sys.argv[1:]
exec(open(__file__.replace('step1a.py', 'step1u.py')).read().replace("if __name__ == '__main__':\n    main()", ''))

ASTATS = dict(nodes=0, pruned=0, zero_nodes=0, leaves_posdim=0)


def search_assign(case):
    k = case.k
    pairs = case.pairs
    # order: BFS-ish so that each new pair touches blocks already seen
    order = []
    seenb = set()
    rest = list(range(len(pairs)))
    while rest:
        best = max(rest, key=lambda i: (len(set(pairs[i]) & seenb), pairs[i][0] == pairs[i][1]))
        order.append(best); rest.remove(best); seenb |= set(pairs[best])
    nnew = THRESH - k
    R = case.R

    def rec(eqs, idx, newreps, path):
        ASTATS['nodes'] += 1
        J = R.ideal([case.E1] + eqs)
        if J.groebner_basis() == [R(1)]:
            ASTATS['pruned'] += 1
            return
        d = J.dimension()
        if d == 0:
            ASTATS['zero_nodes'] += 1
            K = J + R.ideal([case.E2, case.E3])
            if K.groebner_basis() != [R(1)]:
                handle_points(case, K, path)
            return
        if idx == len(order):
            ASTATS['leaves_posdim'] += 1
            K = J + R.ideal([case.E2, case.E3])
            for Q in primes_of(case, K):
                if Q.dimension() == 0:
                    handle_points(case, Q, path)
                else:
                    # all diagonal classes assigned: any point of Q has <= 4 values
                    STATS['families'] += 1
                    FAMILIES.append((case.lab, path, [str(g) for g in Q.gens()]))
                    log(f'!!! FAMILY (assignment leaf): lab={case.lab} path={path} dim={Q.dimension()} gens={Q.gens()}')
            return
        e = order[idx]
        fe = case.diags[e]
        nm = 'T%d%d' % pairs[e]
        for j in range(k):
            rec(eqs + [case.num(fe - case.sides[j])], idx + 1, newreps, path + [f'{nm}=S{j}'])
        for t in range(len(newreps)):
            rec(eqs + [case.num(fe - case.diags[newreps[t]])], idx + 1, newreps, path + [f'{nm}=N{t}'])
        if len(newreps) < nnew:
            rec(eqs, idx + 1, newreps + [e], path + [f'{nm}=N{len(newreps)}'])

    rec([], 0, [], [])


def main_a():
    parts = rgs_partitions()
    reps = sorted({canon(p) for p in parts}, key=lambda t: (max(t), t))
    todo = parts if CHECK_ALL else reps
    if ONLY is not None:
        todo = [ONLY]
    MAXK = 4
    for x in sys.argv:
        if x.startswith('--maxk='):
            MAXK = int(x[7:])
    todo = [t for t in todo if max(t) + 1 <= MAXK]
    log(f'[assignment method] THRESH={THRESH} partitions: {len(parts)}; dihedral classes: {len(reps)}; processing {len(todo)}')
    for lab in sorted(todo, key=lambda t: (max(t), t)):
        t1 = time.time()
        case = Case(lab)
        n0 = dict(ASTATS)
        search_assign(case)
        log(f'[{lab}] k={case.k} h={len(case.pairs)} nodes={ASTATS["nodes"] - n0["nodes"]} '
            f'zero_nodes={ASTATS["zero_nodes"] - n0["zero_nodes"]} {time.time() - t1:.1f}s total {time.time() - T0:.0f}s')
    log('SUMMARY', STATS, ASTATS)
    log('FAMILIES', FAMILIES)
    log('FOUND (<=4 values):')
    for r in FOUND:
        log('  ', json.dumps(r))
    json.dump(dict(stats=STATS, astats=ASTATS, found=FOUND, families=FAMILIES), open(OUT + '.json', 'w'),
              indent=1, default=str)


main_a()
