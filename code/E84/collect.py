"""Collect the Singular decisions of one level and write the survivors.

Usage: collect.py <n> <in.json> <prefix> <nshards> <out.json>
Checks that every colouring was either rejected by the two-circle rule or decided exactly once by
Singular, and that every shard printed DONE.  out.json = {"n", "reps": surviving codes, "info": [...]}.
Also writes <prefix>_decisions.txt: one line per input colouring, sorted by its index: the index, the
code, and T (two-circle rule), P0 (minors), P1 (after a saturation) or S (survivor) with its ideal.
"""
import sys, json, collections

n, fin, prefix, nsh, fout = int(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
reps = json.load(open(fin))['reps']
tc = set(json.load(open(prefix + '_twocircle.json'))['twocircle_fail_ids'])
dec = {}
stat = collections.Counter()
dims = collections.Counter()
info = {}
for k in range(nsh):
    lines = open('%s_%d.out' % (prefix, k)).read().split('\n')
    assert 'DONE' in lines, 'shard %d did not finish' % k
    for line in lines:
        if not line or line == 'DONE':
            continue
        parts = line.split(' ', 2)
        i = int(parts[0])
        assert i not in dec, 'decided twice: %d' % i
        assert parts[1] in ('P0', 'P1', 'S'), 'unexpected line: %s' % line[:80]
        dec[i] = line.split(' ', 1)[1]
        stat[parts[1]] += 1
        if parts[1] == 'S':
            d, ideal = parts[2].split(' | ', 1)
            info[i] = (int(d), ideal)
            dims[int(d)] += 1
missing = [i for i in range(len(reps)) if i not in tc and i not in dec]
extra = [i for i in dec if i in tc or i >= len(reps)]
assert not missing and not extra, (missing[:5], extra[:5])
assert len(tc) + stat['P0'] + stat['P1'] + stat['S'] == len(reps)
surv = sorted(info)
with open(prefix + '_decisions.txt', 'w') as f:
    for i in range(len(reps)):
        f.write('%d %d %s\n' % (i, reps[i], 'T' if i in tc else dec[i]))
json.dump({'n': n, 'reps': [reps[i] for i in surv], 'dim': [info[i][0] for i in surv],
           'ideal': [info[i][1] for i in surv], 'input_ids': surv}, open(fout, 'w'))
print('level %d: input %d, two-circle %d, P0 (minors) %d, P1 (saturation) %d, survivors %d; '
      'survivor dimensions %s; coverage complete: True'
      % (n, len(reps), len(tc), stat['P0'], stat['P1'], stat['S'], dict(sorted(dims.items()))))
