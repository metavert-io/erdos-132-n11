# Exact analysis of every positive-dimensional leaf reported in the given output files:
# decompose (minimal associated primes) and print each component's generators.  Each component must
# contain u_i - 1 for some angle variable (angle 0, impossible); reproduce.sh checks this.
# Conceptual reason: f(a,b) - f(a,c) = (a-1)(b-c)(abc+1)/(abc), so a diagonal equality between
# different blocks forces a = 1 or abc = -1 (impossible for angles in (0, pi/3)) or merges two blocks.
import sys, re, ast
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hept import *
NLEAVES = [0]; ALLOK = [True]
for fn in sys.argv[1:]:
    cur = None
    for line in open(fn):
        m = re.match(r'\[(\d+)\] lab=(\(.*?\)) k=', line)
        if m: cur = ast.literal_eval(m.group(2)); continue
        m = re.search(r'POSDIM leaf labels= (\[.*\])\s+dim=', line)
        if not m: continue
        labels = ast.literal_eval(m.group(1))
        R, xs, base, side, diag = model(cur)
        eqs = []
        newfirst = {}
        for mm, (kind, b) in enumerate(labels):
            if kind == 's':
                e = num(diag[mm] - side[b])
            else:
                if b not in newfirst: newfirst[b] = mm; continue
                e = num(diag[mm] - diag[newfirst[b]])
            if e != 0: eqs.append(R(e))
        I = R.ideal(base + eqs)
        NLEAVES[0] += 1
        print('lab', cur, 'labels', labels, 'dim', I.dimension())
        for Pr in I.minimal_associated_primes():
            hit = [str(x) for x in xs if (x - 1) in Pr]   # exact ideal membership
            if not hit:
                ALLOK[0] = False
            print('   PRIME dim', Pr.dimension(), ':', Pr.gens(), ' contains u-1 for:', hit)
        sys.stdout.flush()
print('POSDIM leaves processed:', NLEAVES[0], '; every component contains some u_i - 1:', ALLOK[0])
