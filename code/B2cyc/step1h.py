"""Step 1, third method (independent cross-check for k = 4 blocks): closure from the start.
Modes: default = one diagonal class e (edge portfolio, loops first); --two = two diagonal classes e1, e2 at once, branching over
(j1, j2) in 4x4 (this mode completes all 33 four-block classes; it is the one run by reproduce.sh).  --per = Sage alarm per attempt (seconds).
For a partition with exactly 4 distinct angle values, all <= 4 values are side values, so the diagonal
class T_e (e = first block pair) equals some side S_j.  For each j take the minimal primes of
I_P + <numerator(T_e - S_j)> (drop coarse/never primes as in step1u) and run step1u's process():
0-dim primes -> exact points; positive-dimensional primes -> pigeonhole branching on 5 classes.
"""
import sys, time, json, itertools
exec(open(__file__.replace('step1h.py', 'step1u.py')).read().replace("if __name__ == '__main__':\n    main()", ''))


TIMEOUTS = []
PER_PART = 150
EDGE = None
LIST = None
for _a in sys.argv:
    if _a.startswith('--per='):
        PER_PART = int(_a[6:])
    if _a.startswith('--edge='):
        EDGE = int(_a[7:])
    if _a.startswith('--list='):
        LIST = [tuple(int(c) for c in s) for s in _a[7:].split(';')]


TWO = '--two' in sys.argv


def run_two(case, lab, t1):
    """k=4: every diagonal class equals a side, so T_e1 = S_j1 and T_e2 = S_j2 for some (j1, j2)."""
    from sage.all import alarm, cancel_alarm
    from cysignals.signals import AlarmInterrupt
    edges = sorted(range(len(case.pairs)), key=lambda i: (case.pairs[i][0] != case.pairs[i][1], i))
    for e1, e2 in itertools.combinations(edges, 2):
        seen = set(); nfound0 = len(FOUND); dims = []
        try:
            alarm(PER_PART)
            for j1 in range(case.k):
                for j2 in range(case.k):
                    J = case.I0 + case.R.ideal([case.num(case.diags[e1] - case.sides[j1]),
                                                case.num(case.diags[e2] - case.sides[j2])])
                    prs = primes_of(case, J)
                    dims.append([Q.dimension() for Q in prs])
                    for Q in prs:
                        process(case, Q, 1, seen, ['T%d%d=S%d' % (case.pairs[e1] + (j1,)), 'T%d%d=S%d' % (case.pairs[e2] + (j2,))])
            cancel_alarm()
        except AlarmInterrupt:
            log(f'[{lab}] two-edge e1={case.pairs[e1]} e2={case.pairs[e2]} timeout after {PER_PART}s ({len(dims)}/16 done)')
            del FOUND[nfound0:]
            continue
        log(f'[{lab}] two-edge e1={case.pairs[e1]} e2={case.pairs[e2]} prime dims={dims} {time.time() - t1:.1f}s stats {STATS}')
        return True
    return False


def main_h():
    parts = rgs_partitions()
    reps = sorted({canon(p) for p in parts}, key=lambda t: (max(t), t))
    todo = [t for t in (parts if CHECK_ALL else reps) if max(t) + 1 == 4]
    if ONLY is not None:
        todo = [ONLY]
    if LIST is not None:
        todo = LIST
    log(f'[hybrid method, k=4] processing {len(todo)} partitions')
    from sage.all import alarm, cancel_alarm
    from cysignals.signals import AlarmInterrupt
    for lab in todo:
        t1 = time.time()
        case = Case(lab)
        if TWO:
            if not run_two(case, lab, t1):
                TIMEOUTS.append(lab); log(f'[{lab}] TIMEOUT for every edge pair tried')
            continue
        # edge portfolio: loops first; any diagonal class e is valid for the pigeonhole step
        edges = sorted(range(len(case.pairs)), key=lambda i: (case.pairs[i][0] != case.pairs[i][1], i))
        if EDGE is not None:
            edges = [EDGE]
        done = False
        for e in edges:
            seen = set()
            fe = case.diags[e]
            nprimes = []
            nfound0 = len(FOUND)
            try:
                alarm(PER_PART)
                for j in range(case.k):
                    J = case.I0 + case.R.ideal([case.num(fe - case.sides[j])])
                    prs = primes_of(case, J)
                    nprimes.append([Q.dimension() for Q in prs])
                    for Q in prs:
                        process(case, Q, 1, seen, ['T%d%d=S%d' % (case.pairs[e] + (j,))])
                cancel_alarm()
            except AlarmInterrupt:
                log(f'[{lab}] e={case.pairs[e]} timeout after {PER_PART}s (j done = {len(nprimes)}); trying next edge')
                del FOUND[nfound0:]
                continue
            log(f'[{lab}] e={case.pairs[e]} prime dims per j={nprimes} {time.time() - t1:.1f}s total {time.time() - T0:.0f}s stats {STATS}')
            done = True
            break
        if not done:
            TIMEOUTS.append(lab)
            log(f'[{lab}] TIMEOUT for every edge tried')
    log('SUMMARY', STATS)
    log('TIMEOUTS', len(TIMEOUTS), TIMEOUTS)
    log('FAMILIES', FAMILIES)
    log('FOUND (<=THRESH values):')
    for r in FOUND:
        log('  ', json.dumps(r))
    json.dump(dict(stats=STATS, found=FOUND, families=FAMILIES), open(OUT + '.json', 'w'), indent=1, default=str)


main_h()
