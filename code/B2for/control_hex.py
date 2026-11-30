"""Positive control for the whole F1 pipeline: every 6-subset of a regular N-gon (N <= 40) with three
pairwise-crossing longest chords, <= 4 other chord lengths, D only on 2-step chords and valid D rules,
must have its canonical colouring in the kept set f1_keep.json."""
import itertools, json
from common import *
keep = set(tuple(c) for c in json.load(open('f1_keep.json')))
f1 = json.load(open('f1_reps.json')); order = f1['order']; reps = set(tuple(c) for c in f1['reps'])
P = pairs_of(6); idx = {pq: k for k, pq in enumerate(P)}; G = dihedral(6)
two = {idx[(min(i, (i + 2) % 6), max(i, (i + 2) % 6))] for i in range(6)}
tested = 0; missing = 0; classes = set()
for N in range(6, 41):
    ms = N // 2
    def step(a, b):
        d = abs(a - b) % N
        return min(d, N - d)
    for S in itertools.combinations(range(N), 6):
        if any(step(S[i], S[i + 3]) != ms for i in range(3)):
            continue
        st = [step(S[i], S[j]) for (i, j) in P]
        if len(set(st) - {ms}) > 4:
            continue
        if any(st[k] == ms and k not in two and P[k][1] - P[k][0] != 3 for k in range(15)):
            continue
        mp = {ms: 0}; col = []
        for s in st:
            if s not in mp:
                mp[s] = len(mp)
            col.append(mp[s])
        dp = [P[k] for k in range(15) if col[k] == 0]
        if not dgraph_ok(6, dp):
            continue
        tested += 1
        c = canon(tuple(col), 6, G, idx, order)
        classes.add(c)
        if c not in keep:
            missing += 1
            print('MISSING', N, S, c, 'in reps' if c in reps else 'not in reps')
print('tested', tested, 'distinct classes', len(classes), 'missing', missing)
