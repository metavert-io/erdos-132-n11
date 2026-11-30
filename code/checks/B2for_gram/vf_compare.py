import json, sys, collections
import os
B2FOR = os.environ.get('B2FOR_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'B2for'))
reps = [tuple(c) for c in json.load(open(os.path.join(B2FOR, 'f1_reps.json')))['reps']]
ridx = {c: i for i, c in enumerate(reps)}
fsurv = {}
for fn in ('f1_surv_0.jsonl', 'f1_surv_1.jsonl'):
    for line in open(os.path.join(B2FOR, fn)):
        line = line.strip()
        if not line: continue
        o = json.loads(line)
        fsurv[ridx[tuple(o['col'])]] = o
keep = {ridx[tuple(c)] for c in json.load(open(os.path.join(B2FOR, 'f1_keep.json')))}
allsurv = {ridx[tuple(c)] for c in json.load(open(os.path.join(B2FOR, 'f1_allsurv.json')))}
print('for: survivors', len(fsurv), 'allsurv.json', len(allsurv), 'same' if set(fsurv) == allsurv else 'DIFFER', 'keep', len(keep))
print('for survivor dims', collections.Counter(o['dim'] for o in fsurv.values()))
mine = {}
ids = []
for fn in sys.argv[1:]:
    for line in open(fn):
        t = line.split()
        if not t or not t[0].isdigit(): continue
        i = int(t[0])
        if i >= 10**6: continue
        ids.append(i)
        mine[i] = (int(t[1]), int(t[2]), line.strip())
cnt = collections.Counter(ids)
cov_missing = len(set(range(len(reps))) - set(cnt))
cov_dups = sum(1 for v in cnt.values() if v > 1)
cov_oor = sum(1 for i in cnt if not 0 <= i < len(reps))
print('coverage: rows', len(ids), 'unique ids', len(cnt), 'missing', cov_missing, 'duplicates', cov_dups,
      'out of range', cov_oor)
print('mine: decided', len(mine), 'of', len(reps), 'missing', len(set(range(len(reps))) - set(mine)))
st = collections.Counter(v[0] for v in mine.values())
print('mine stages (1=minors,2=values,3=triangles,0=kept):', dict(st))
print('mine kept dims', collections.Counter(v[1] for v in mine.values() if v[0] == 0))
mkept = {i for i, v in mine.items() if v[0] == 0}
fkept = set(fsurv)
a = sorted(mkept - fkept); b = sorted(fkept - mkept)
print('kept by me, pruned by for:', len(a), a[:20])
print('pruned by me, kept by for:', len(b))
for i in b:
    print('  rep', i, reps[i], 'for dim', fsurv[i]['dim'], 'for realisable/posdim-kept' if i in keep else 'for: not kept after realisation', 'my stage', mine[i][0])
both = sorted(mkept & fkept)
# f1_gb.py's 'dim' is computed in Q[s1..s4] and so counts the 4 - nv unused variables; correct it here
fdim = {i: fsurv[i]['dim'] - (4 - fsurv[i]['nv']) for i in both}
dd = [(i, mine[i][1], fdim[i]) for i in both if mine[i][1] != fdim[i]]
print('kept by both:', len(both), 'dim mismatches', len(dd), dd[:20])
print('for keep-set (98) all kept by me:', keep <= mkept)
json.dump({'mine_kept': sorted(mkept), 'kept_me_not_for': a, 'kept_for_not_me': b, 'dim_mismatch': dd}, open('vf_compare.json', 'w'))
if a or b or dd or cov_missing or cov_dups or cov_oor or not keep <= mkept:
    print('DISAGREEMENT OR INCOMPLETE COVERAGE')
    sys.exit(1)
