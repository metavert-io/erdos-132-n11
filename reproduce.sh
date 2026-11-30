#!/usr/bin/env bash
# Reproduce every computation behind the proof that no 11-point counterexample to Erdos Problem #132
# exists, from scratch, in a fresh working directory, and check the results against recorded SHA-256
# hashes (expected/SHA256SUMS).
#
# Usage:   ./reproduce.sh [WORKDIR]
# Needs:   PY      a Python 3 (>= 3.10) with python-flint installed  (default: python3)
#          SAGE    a SageMath executable (tested: SageMath 10.10)      (default: sage)
#          SAGE_PYTHON  a Python that can "import sage.all" (default: "$SAGE -python" if that works,
#                  else python3 if it can import sage; for a conda-forge Sage use the env's python)
#          SINGULAR  a Singular executable (tested: 4.4.1)  (default: Singular if on PATH, else "$SAGE -singular")
#          JOBS    1 or 2: run the two shards of each large stage in parallel (default: 2)
# Every job runs under "nice -n ${NICE:-10}".  Wall time of the reference runs: 32-34 minutes on a
# shared 18-core Apple-silicon machine with JOBS=2 (most of it in the Groebner passes over the 54,684
# hexagon orbits, the k = 4 heptagon cross-check and the two implementations of the E8(4) classification).
# RECORD=1 records a new reference instead of comparing.
#
# What is compared: for each stage a result file in WORKDIR/results/ (the program output with run
# times masked, or the program's data file).  Logs with full output are in WORKDIR/logs/.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PY:-python3}"
SAGE="${SAGE:-sage}"
NICE="${NICE:-10}"
JOBS="${JOBS:-2}"
if [ -z "${SAGE_PYTHON:-}" ]; then
  if $SAGE -python -c "import sage.all" >/dev/null 2>&1; then SAGE_PYTHON="$SAGE -python"
  elif python3 -c "import sage.all" >/dev/null 2>&1; then SAGE_PYTHON="python3"
  else echo "cannot find a Python that imports sage.all; set SAGE_PYTHON" >&2; exit 2; fi
fi
if [ -z "${SINGULAR:-}" ]; then
  if command -v Singular >/dev/null 2>&1; then SINGULAR="Singular"; else SINGULAR="$SAGE -singular"; fi
fi
WORK="${1:-$(mktemp -d "${TMPDIR:-/tmp}/erdos132-n11.XXXXXX")}"
mkdir -p "$WORK"
WORK="$(cd "$WORK" && pwd)"
if [ -e "$WORK/code" ]; then echo "WORKDIR $WORK already has a code/ folder; give an empty directory" >&2; exit 2; fi
cp -R "$HERE/code" "$WORK/code"
mkdir -p "$WORK/logs" "$WORK/results"
export PYTHONHASHSEED=0
L="$WORK/logs"; R="$WORK/results"; C="$WORK/code"
FAIL=0
T_ALL=$(date +%s)

note() { printf '%s  %s\n' "$(date -u +%H:%M:%S)" "$*"; }
# run a stage: name, directory, command...; output to logs/<name>.log; stops nothing on failure
stage() {
  local name="$1" dir="$2"; shift 2
  local t0=$(date +%s)
  note "start $name"
  ( cd "$dir" && nice -n "$NICE" "$@" ) > "$L/$name.log" 2>&1
  local rc=$?
  note "end   $name (exit $rc, $(( $(date +%s) - t0 ))s)"
  if [ $rc -ne 0 ]; then FAIL=1; echo "  !! $name failed, see $L/$name.log"; tail -5 "$L/$name.log"; fi
  return $rc
}
# mask run times so that outputs can be hashed
mask() { "$PY" -I -c '
import re, sys
for line in open(sys.argv[1], encoding="utf-8", errors="replace"):
    line = re.sub(r"\btime:? ?\d+(\.\d+)?s?\b", "time X", line)
    line = re.sub(r"\b\d+\.\d+s\b", "Xs", line)
    line = re.sub(r"\btotal \d+s\b", "total Xs", line)
    sys.stdout.write(line)
' "$1"; }

note "workdir $WORK"
note "versions: $("$PY" -c 'import sys, flint; print("Python", sys.version.split()[0], "python-flint", flint.__version__)' 2>&1 | tail -1); SageMath $($SAGE_PYTHON -c "import sage.version as v; print(v.version)" 2>&1 | tail -1); Singular $(echo 'system("version");' | $SINGULAR -q 2>&1 | tail -1)"

# ---- Branch A and B1 (exact arithmetic in cyclotomic fields, python-flint) -------------------------
stage A_models  "$C/A_B1" "$PY" models_check.py
stage A_branchA "$C/A_B1" "$PY" branchA.py
stage A_checkA  "$C/A_B1" "$PY" checkA.py
stage B1        "$C/A_B1" "$PY" branchB1.py
mask "$L/A_models.log"  > "$R/A_models.txt"
mask "$L/A_branchA.log" > "$R/A_branchA.txt"
mask "$L/A_checkA.log"  > "$R/A_checkA.txt"
mask "$L/B1.log"        > "$R/B1_branchB1.txt"

# ---- E8(4): planar 8-point sets with at most four distances, classified by computer ------------------
# (the input of Branch B1; continued to 9 and 10 points as a cross-check against Erdos-Fishburn)
stage E84 "$C/E84" env SAGE_PYTHON="$SAGE_PYTHON" SINGULAR="$SINGULAR" JOBS="$JOBS" bash run.sh
for f in l6_orbits L6_collect L7_join L7_collect L8_join L8_collect final8 L9_join L9_collect final9 \
         L10_join controls tc_check; do
  mask "$C/E84/$f.log" > "$R/E84_$f.txt"
done
for f in l6_orbits.json L6_decisions.txt L6_surv.json L7_surv.json L8_surv.json L9_surv.json L10_cand.json; do
  cp "$C/E84/$f" "$R/E84_$f"
done

# ---- Branch B2-cyc (diameter graph C7): heptagons, then extensions of R7 ---------------------------
stage B2cyc_step1a "$C/B2cyc" $SAGE_PYTHON step1a.py step1a_out.txt
stage B2cyc_step1u "$C/B2cyc" $SAGE_PYTHON step1u.py step1u_k123_out.txt --maxk=3
# (k = 4 cross-check: tries edge pairs in turn, each with a time limit of --per seconds, until one completes.
#  The limit is a Sage alarm that interrupts Singular/PARI; under heavy load an interrupted computation can
#  leave their state corrupt and the process can crash (seen once, 2026-11-30, with an identical rerun).
#  A crash is retried once in a fresh process; the compared conclusion lines do not depend on timing.)
F0=$FAIL
if ! stage B2cyc_step1h "$C/B2cyc" $SAGE_PYTHON step1h.py step1h_two_k4_out.txt --two --per=${STEP1H_PER:-90}; then
  FAIL=$F0
  cp "$L/B2cyc_step1h.log" "$L/B2cyc_step1h.first-attempt.log"
  note "retrying B2cyc_step1h once in a fresh process"
  stage B2cyc_step1h "$C/B2cyc" $SAGE_PYTHON step1h.py step1h_two_k4_out.txt --two --per=${STEP1H_PER:-90}
fi
stage B2cyc_ext    "$C/B2cyc" "$PY" ext.py
# positive control: with 5 values allowed (and <= 3 angle blocks) the search must find R7 and the
# same eight non-regular heptagons as the separate implementation below
stage B2cyc_ctl5   "$C/B2cyc" $SAGE_PYTHON step1a.py ctl_bound5_k123_out.txt --thresh=5 --maxk=3
mask "$C/B2cyc/step1a_out.txt" > "$R/B2cyc_step1a.txt"
mask "$C/B2cyc/step1u_k123_out.txt" > "$R/B2cyc_step1u_k123.txt"
# the k = 4 cross-check uses per-attempt time limits, so only its conclusion is compared
grep -E '^(SUMMARY|TIMEOUTS|FAMILIES|FOUND|   \{)' "$C/B2cyc/step1h_two_k4_out.txt" | sed -E 's/^SUMMARY .*/SUMMARY (masked)/' > "$R/B2cyc_step1h_two_k4.txt"
mask "$L/B2cyc_ext.log" > "$R/B2cyc_ext.txt"
mask "$C/B2cyc/ctl_bound5_k123_out.txt" > "$R/B2cyc_ctl_bound5_k123.txt"

# ---- Branch B2-for (forest diameter graph): hexagons, octagons, completion ------------------------
stage B2for_f1_enum "$C/B2for" $SAGE_PYTHON f1_enum.py f1_reps.json
if [ "$JOBS" -ge 2 ]; then
  stage B2for_f1_gb_0 "$C/B2for" $SAGE_PYTHON f1_gb.py 0 2 f1_surv_0.jsonl & P0=$!
  stage B2for_f1_gb_1 "$C/B2for" $SAGE_PYTHON f1_gb.py 1 2 f1_surv_1.jsonl & P1=$!
  wait $P0 || FAIL=1; wait $P1 || FAIL=1
else
  stage B2for_f1_gb_0 "$C/B2for" $SAGE_PYTHON f1_gb.py 0 2 f1_surv_0.jsonl
  stage B2for_f1_gb_1 "$C/B2for" $SAGE_PYTHON f1_gb.py 1 2 f1_surv_1.jsonl
fi
grep -q "^part 0 " "$L/B2for_f1_gb_0.log" || { FAIL=1; echo "  !! f1_gb shard 0 did not finish"; }
grep -q "^part 1 " "$L/B2for_f1_gb_1.log" || { FAIL=1; echo "  !! f1_gb shard 1 did not finish"; }
stage B2for_f1_real "$C/B2for" $SAGE_PYTHON f1_real.py f1_keep.json
stage B2for_f2_join "$C/B2for" $SAGE_PYTHON f2_join.py f1_keep.json f2_octreps.json --minvals=3
stage B2for_f2_gb   "$C/B2for" $SAGE_PYTHON f2_gb.py f2_octreps.json 0 1 f2_surv.jsonl
stage B2for_f3      "$C/B2for" $SAGE_PYTHON f3_final.py f2_surv.jsonl
for f in f1_reps.json f1_surv_0.jsonl f1_surv_1.jsonl f1_keep.json f2_octreps.json f2_surv.jsonl; do
  cp "$C/B2for/$f" "$R/B2for_$f"
done
for s in f1_enum f1_gb_0 f1_gb_1 f1_real f2_join f2_gb f3; do mask "$L/B2for_$s.log" > "$R/B2for_$s.txt"; done
# B2-for cross-checks: (a) the octagon stage again WITHOUT the hexagon realisation filter (all 547
# Groebner survivors feed the join); (b) every prune decision again with another Groebner algorithm
# (slimgb) and variable order; (c) positive controls from regular polygons.
"$PY" -I -c '
import json, glob, sys
rows = []
for fn in sorted(glob.glob(sys.argv[1] + "/f1_surv_[0-9]*.jsonl")):
    rows += [json.loads(l)["col"] for l in open(fn) if l.strip()]
json.dump(rows, open(sys.argv[1] + "/f1_allsurv.json", "w"))
' "$C/B2for"
stage B2for_relaxed_join "$C/B2for" $SAGE_PYTHON f2_join.py f1_allsurv.json f2_octreps_allsurv.json --minvals=3
stage B2for_relaxed_gb   "$C/B2for" $SAGE_PYTHON f2_gb.py f2_octreps_allsurv.json 0 1 f2_surv_allsurv.jsonl
stage B2for_relaxed_f3   "$C/B2for" $SAGE_PYTHON f3_final.py f2_surv_allsurv.jsonl
if [ "$JOBS" -ge 2 ]; then
  stage B2for_f1_recheck_0 "$C/B2for" $SAGE_PYTHON f1_recheck.py 0 2 & P0=$!
  stage B2for_f1_recheck_1 "$C/B2for" $SAGE_PYTHON f1_recheck.py 1 2 & P1=$!
  wait $P0 || FAIL=1; wait $P1 || FAIL=1
else
  stage B2for_f1_recheck_0 "$C/B2for" $SAGE_PYTHON f1_recheck.py 0 2
  stage B2for_f1_recheck_1 "$C/B2for" $SAGE_PYTHON f1_recheck.py 1 2
fi
stage B2for_f2_recheck   "$C/B2for" $SAGE_PYTHON f2_recheck.py f2_octreps_allsurv.json f2_surv_allsurv.jsonl
stage B2for_control_hex  "$C/B2for" "$PY" control_hex.py
stage B2for_control_oct  "$C/B2for" "$PY" check_controls.py f1_keep.json f2_octreps.json
for s in relaxed_join relaxed_gb relaxed_f3 f1_recheck_0 f1_recheck_1 f2_recheck control_hex control_oct; do
  mask "$L/B2for_$s.log" > "$R/B2for_$s.txt"
done

# ---- Independent re-checks ------------------------------------------------------------------------
# (1) Branches A and B1 again, separate Sage code (circle intersections instead of linear solves)
stage check_A_B1 "$C/checks/A_B1_sage" $SAGE_PYTHON drive.py both
mask "$C/checks/A_B1_sage/out/branchA_sage.txt"  > "$R/check_A.txt"
mask "$C/checks/A_B1_sage/out/branchB1_sage.txt" > "$R/check_B1.txt"
# (2) B2-cyc again: own coordinates model, labelling search, triangular decomposition; R7 extension
stage check_B2cyc_hept "$C/checks/B2cyc_alt" $SAGE_PYTHON run1.py 4 4
stage check_B2cyc_posdim "$C/checks/B2cyc_alt" $SAGE_PYTHON posdim_all.py "$L/check_B2cyc_hept.log"
stage check_B2cyc_ctl5 "$C/checks/B2cyc_alt" $SAGE_PYTHON run1.py 5 3
stage check_B2cyc_ext7 "$C/checks/B2cyc_alt" $SAGE_PYTHON ext7.py
mask "$L/check_B2cyc_hept.log" > "$R/check_B2cyc_hept.txt"
mask "$L/check_B2cyc_ext7.log" > "$R/check_B2cyc_ext7.txt"
cp "$L/check_B2cyc_posdim.log" "$R/check_B2cyc_posdim.txt"
mask "$L/check_B2cyc_ctl5.log" > "$R/check_B2cyc_ctl_bound5_k123.txt"
# (3) B2-for hexagon enumeration again (separate plain-Python code; must give the same orbit set)
stage check_B2for_enum "$C/checks/B2for_gram" "$PY" enum_check.py
mask "$L/check_B2for_enum.log" > "$R/check_B2for_enum.txt"
# (4) B2-for hexagon stage again: Gram-matrix rank formulation in plain Singular, all 54,684 orbits
stage check_B2for_gen "$C/checks/B2for_gram" $SAGE_PYTHON vf_gen.py 2
for k in 0 1; do
  { cat "$C/checks/B2for_gram/vf_decide.sing" "$C/checks/B2for_gram/vf_reps_$k.sing"; echo "quit;"; } > "$C/checks/B2for_gram/run_full_$k.sing"
done
if [ "$JOBS" -ge 2 ]; then
  stage check_B2for_sing_0 "$C/checks/B2for_gram" $SINGULAR -q run_full_0.sing & P0=$!
  stage check_B2for_sing_1 "$C/checks/B2for_gram" $SINGULAR -q run_full_1.sing & P1=$!
  wait $P0 || FAIL=1; wait $P1 || FAIL=1
else
  stage check_B2for_sing_0 "$C/checks/B2for_gram" $SINGULAR -q run_full_0.sing
  stage check_B2for_sing_1 "$C/checks/B2for_gram" $SINGULAR -q run_full_1.sing
fi
for k in 0 1; do
  n=$(grep -c -E '^[0-9]+ ' "$L/check_B2for_sing_$k.log")
  [ "$n" -eq 27342 ] || { FAIL=1; echo "  !! Singular shard $k decided $n of 27342 orbits"; }
done
stage check_B2for_compare "$C/checks/B2for_gram" $SAGE_PYTHON vf_compare.py "$L/check_B2for_sing_0.log" "$L/check_B2for_sing_1.log"
cp "$L/check_B2for_sing_0.log" "$R/check_B2for_sing_0.txt"
cp "$L/check_B2for_sing_1.log" "$R/check_B2for_sing_1.txt"
mask "$L/check_B2for_compare.log" > "$R/check_B2for_compare.txt"
# (5) E8(4) classification again: orbits by augmentation with brute-force canonical forms, Cayley-Menger
#     determinants with a Rabinowitsch saturation in Sage, no two-circle rule; same survivors at every level;
#     then every rejection of levels 6-9 again with FLINT's Groebner engine (independent of Singular)
stage check_E84 "$C/checks/E84_cm" env SAGE_PYTHON="$SAGE_PYTHON" PY="$PY" JOBS="$JOBS" E84_DIR="$C/E84" bash run.sh
for f in e6_lower e6_merge e6_test e7 e8 final2_8 e9 final2_9 e10 compare flint; do
  mask "$C/checks/E84_cm/$f.log" > "$R/check_E84_$f.txt"
done

# ---- Semantic checks: the conclusions themselves, independent of the hashes ------------------------
require() { if ! grep -qE -- "$2" "$R/$1"; then FAIL=1; echo "  !! $1: expected a line matching: $2"; fi; }
forbid()  { if grep -qE -- "$2" "$R/$1"; then FAIL=1; echo "  !! $1: unexpected line matching: $2"; fi; }
count()   { local n; n=$(grep -cE -- "$2" "$R/$1"); if [ "$n" -ne "$3" ]; then FAIL=1; echo "  !! $1: $n lines match $2, expected $3"; fi; }
note "semantic checks"
# Branches A and B1
require A_models.txt '^MODELS OK$'
require A_branchA.txt '^TOTAL counterexamples in Branch A: 0$'
require B1_branchB1.txt '^TOTAL 11-point <=5-distance sets found from E8\(4\) bases: 128;'
require B1_branchB1.txt '^TOTAL counterexamples in Branch B1: 0;'
forbid  B1_branchB1.txt 'COUNTEREXAMPLE'
# B2-cyc: every heptagon found (all methods) has every u of minimal polynomial Phi_14, i.e. it is R7
"$PY" -I -c '
import json, re, sys
PHI14 = "x^6 - x^5 + x^4 - x^3 + x^2 - x + 1"
R = sys.argv[1]; bad = 0
def found(fn):
    return [json.loads(l) for l in open(R + "/" + fn) if l.startswith("   {")]
if found("B2cyc_step1h_two_k4.txt"):
    print("  !! B2cyc_step1h_two_k4.txt: a point was accepted in a four-block partition"); bad = 1
for fn, need in (("B2cyc_step1a.txt", True), ("B2cyc_step1u_k123.txt", True)):
    recs = found(fn)
    if need and not recs:
        print("  !! %s: R7 (positive control) not found" % fn); bad = 1
    for r in recs:
        if not r["u_minpolys"] or any(m != PHI14 for m in r["u_minpolys"]) or r["nvals"] > 4:
            print("  !! %s: a heptagon other than R7: %s" % (fn, r["lab"])); bad = 1
valid = [l for l in open(R + "/check_B2cyc_hept.txt") if "VALID" in l]
if not valid:
    print("  !! check_B2cyc_hept.txt: R7 (positive control) not found"); bad = 1
for l in valid:
    if not l.rstrip().endswith("minpolys= [%r]" % PHI14):
        print("  !! check_B2cyc_hept.txt: a heptagon other than R7: " + l.strip()[:80]); bad = 1
# bound-5 positive controls: both implementations find the same 8 non-regular heptagons
a = sorted({tuple(round(v, 7) for v in r["vals"]) for r in found("B2cyc_ctl_bound5_k123.txt") if r["nvals"] == 5})
b = set()
for l in open(R + "/check_B2cyc_ctl_bound5_k123.txt"):
    m = re.search(r"#distinct= 5  distinct sq values= \[([^]]*)\]", l)
    if m:
        b.add(tuple(sorted(round(float(x), 7) for x in m.group(1).split(","))))
a = sorted(tuple(sorted(t)) for t in a); b = sorted(b)
if len(a) != 8 or a != b:
    print("  !! bound-5 controls: %d and %d five-value heptagons, equal: %s" % (len(a), len(b), a == b)); bad = 1
sys.exit(bad)
' "$R" || FAIL=1
require B2cyc_step1a.txt '^FAMILIES \[\]$'
require B2cyc_step1u_k123.txt '^FAMILIES \[\]$'
require B2cyc_step1h_two_k4.txt '^FAMILIES \[\]$'
require B2cyc_step1h_two_k4.txt '^TIMEOUTS 0 \[\]$'
require B2cyc_ext.txt '^m=4: 0 extension sets'
require B2cyc_ext.txt '^positive control R7\+centre found as 1-point extension'
forbid  B2cyc_ext.txt 'POSITIVE CONTROL FAILED'
require check_B2cyc_hept.txt '^leaf variety counts checked against vdim\(radical\): [0-9]+'
forbid  check_B2cyc_hept.txt 'VARIETY COUNT MISMATCH'
require check_B2cyc_posdim.txt 'every component contains some u_i - 1: True$'
n_posdim=$(grep -c 'POSDIM leaf' "$R/check_B2cyc_hept.txt")
require check_B2cyc_posdim.txt "^POSDIM leaves processed: $n_posdim ;"
n_prime=$(grep -c 'PRIME dim' "$R/check_B2cyc_posdim.txt")
[ "$n_prime" -ge "$n_posdim" ] || { FAIL=1; echo "  !! check_B2cyc_posdim.txt: $n_prime components for $n_posdim leaves"; }
require check_B2cyc_ext7.txt '^extensions by 4 points: 0 '
# B2-for
require B2for_f1_enum.txt 'leaves \(after filters\) 645755 orbit reps 54684 '
require check_B2for_enum.txt '^colourings 645755 orbits 54684$'
require check_B2for_enum.txt 'same orbit set'
require B2for_f1_real.txt "'0dim_real': 60, '0dim_none': 449, 'posdim': 38, 'total': 547"
require B2for_f2_join.txt 'octagon orbit reps 13 '
require B2for_relaxed_join.txt 'octagon orbit reps 778 '
for f in B2for_f3.txt B2for_relaxed_f3.txt; do
  require "$f" '^TOTAL exact Y8 \(labelled solutions\): 7 '
  count   "$f" '11-set' 4
  count   "$f" "11-set .*'mult\(s1\.\.s4,D\)': \[11, 11, 11, 11, 11\], 'counterexample': False" 4
  forbid  "$f" "'counterexample': True|interval-pass but exact-fail|POSITIVE-DIMENSIONAL"
done
for f in B2for_f1_recheck_0.txt B2for_f1_recheck_1.txt; do require "$f" "'total': 27342, .*'mismatch': 0"; forbid "$f" '^MISMATCH'; done
require B2for_f2_recheck.txt "'total': 778, .*'mismatch': 0"
forbid  B2for_f2_recheck.txt '^MISMATCH'
require B2for_control_hex.txt '^tested 1985 distinct classes 12 missing 0$'
count   B2for_control_oct.txt '^(R8|R10-2|R11-3) ' 57
forbid  B2for_control_oct.txt 'False|NOT in octreps'
require check_B2for_compare.txt '^coverage: rows 54684 unique ids 54684 missing 0 duplicates 0 out of range 0$'
require check_B2for_compare.txt '^kept by me, pruned by for: 0 '
require check_B2for_compare.txt '^pruned by me, kept by for: 0$'
require check_B2for_compare.txt 'dim mismatches 0 '
require check_B2for_compare.txt 'all kept by me: True$'
forbid  check_B2for_compare.txt 'DISAGREEMENT'
# E8(4) classification (Branch B1's input) and its cross-checks
require E84_l6_orbits.txt '^scan count equals Burnside count: True$'
require E84_L6_collect.txt '^level 6: input 67685, two-circle 14012, P0 \(minors\) 48707, P1 \(saturation\) 4855, survivors 111;'
require E84_L8_collect.txt 'survivors 14; survivor dimensions \{0: 14\}; coverage complete: True$'
count   E84_final8.txt '^survivor [0-9]+: colours 4,' 14
require E84_final8.txt '^TOTAL survivors 14, complex solutions 22, planar realisations 22, distinct similarity classes 15$'
require E84_final8.txt '^realisations not similar to a base: 0; base classes realised: 15 of 15$'
require E84_final8.txt '^E8\(4\) CLASSIFICATION MATCHES THE 39 KNOWN SETS \(15 CLASSES\)'
forbid  E84_final8.txt 'NOT A KNOWN CLASS|DISAGREES'
require E84_final9.txt '^E9\(4\) CLASSIFICATION MATCHES THE 4 KNOWN SETS \(4 CLASSES\)'
require E84_L10_join.txt '; 0 orbits;'
require E84_controls.txt '^CONTROLS OK'
require E84_controls.txt '^level 8: 513 subsets tested, 14 distinct survivor orbits hit \(of 14 survivors\), missing 0$'
require E84_tc_check.txt '^TWO-CIRCLE RULE REDUNDANT: True$'
require check_E84_e6_lower.txt '^level 5: 513 orbits, Burnside 513$'
require check_E84_e6_merge.txt '^level 6: 67685 orbits, Burnside 67685$'
require check_E84_e6_test.txt '^level 6: 67685 orbits tested, 111 survive the Cayley-Menger test$'
require check_E84_final2_8.txt '^survivors 14, solutions 22, realisations 22, similarity classes 15, unknown 0, known classes covered 15 of 15$'
require check_E84_final2_8.txt '^SECOND IMPLEMENTATION: E8\(4\) AGREES WITH THE KNOWN LIST'
require check_E84_final2_9.txt '^SECOND IMPLEMENTATION: E9\(4\) AGREES WITH THE KNOWN LIST'
require check_E84_e10.txt '; 0 orbits;'
require check_E84_compare.txt '^IMPLEMENTATIONS AGREE: True$'
count   check_E84_compare.txt 'identical: True$' 6
require check_E84_flint.txt '^level 6: 67685 colourings; 67574 rejected by the Singular-based tests, 67574 of them confirmed by FLINT'
require check_E84_flint.txt '^level 7: 37 colourings; 1 rejected by the Singular-based tests, 1 of them confirmed by FLINT'
count   check_E84_flint.txt 'survivors with a constant: 0$' 4
require check_E84_flint.txt '^FLINT CONFIRMS EVERY REJECTION: True$'
# re-checks of Branches A and B1
require check_A.txt "T1: 6 extension pairs"
require check_A.txt "T2: 3 extension pairs"
require check_A.txt "C: 0 extension pairs"
require check_A.txt "R9: 0 extension pairs"
forbid  check_A.txt ", True\): "
require check_B1.txt "^TOTAL 128 "
forbid  check_B1.txt "counterexamples=[1-9]"

# ---- Verdict --------------------------------------------------------------------------------------
note "conclusions:"
grep -h "TOTAL counterexamples" "$R/A_branchA.txt" "$R/B1_branchB1.txt" | sed 's/^/  /'
grep -h "CLASSIFICATION" "$R/E84_final8.txt" "$R/E84_final9.txt" | sed 's/^/  E8(4): /'
grep -h "IMPLEMENTATIONS AGREE" "$R/check_E84_compare.txt" | sed 's/^/  E8(4) re-check: /'
grep -h "FLINT CONFIRMS" "$R/check_E84_flint.txt" | sed 's/^/  E8(4) re-check: /'
grep -h "^m=4" "$R/B2cyc_ext.txt" | sed 's/^/  B2-cyc: /'
grep -h "11-set\|TOTAL exact Y8" "$R/B2for_f3.txt" | sed 's/^/  B2-for: /'
grep -h "mismatch" "$R/B2for_f1_recheck_0.txt" "$R/B2for_f1_recheck_1.txt" "$R/B2for_f2_recheck.txt" | sed 's/^/  re-check: /'
grep -h "kept by me, pruned by\|pruned by me, kept by" "$R/check_B2for_compare.txt" | sed 's/^/  Gram re-check: /'
cd "$R"
if command -v sha256sum >/dev/null 2>&1; then SHA="sha256sum"; else SHA="shasum -a 256"; fi
$SHA * > "$WORK/SHA256SUMS.this-run"
if [ -f "$HERE/expected/SHA256SUMS" ]; then
  if $SHA -c "$HERE/expected/SHA256SUMS" > "$WORK/hash-check.txt" 2>&1; then
    note "all $(wc -l < "$HERE/expected/SHA256SUMS" | tr -d ' ') result hashes match expected/SHA256SUMS"
  else
    FAIL=1; note "HASH MISMATCH:"; grep -v ': OK$' "$WORK/hash-check.txt"
  fi
elif [ "${RECORD:-0}" = 1 ]; then
  note "RECORD=1: no comparison; hashes of this run are in $WORK/SHA256SUMS.this-run"
else
  FAIL=1; note "expected/SHA256SUMS is missing (set RECORD=1 to record a new reference run)"
fi
note "total wall time $(( $(date +%s) - T_ALL ))s; workdir $WORK"
if [ $FAIL -ne 0 ]; then note "REPRODUCTION FAILED"; exit 1; fi
note "REPRODUCTION OK"
