#!/usr/bin/env bash
# Computer classification of planar sets with at most four distances on 8 points (used by Branch B1),
# continued to 9 and 10 points as a cross-check.  Run in this folder.
# Needs: SAGE_PYTHON (a Python that imports sage.all), SINGULAR; JOBS = number of Singular shards.
set -u
SP="${SAGE_PYTHON:?set SAGE_PYTHON}"; SING="${SINGULAR:?set SINGULAR}"; J="${JOBS:-2}"
step() { "$@" || { echo "!! failed: $*" >&2; exit 1; }; }
singular_level() {   # n input prefix: two-circle rule + decide.sing on every colouring, then collect
  step $SP mk_sing.py "$1" "$2" "$J" "$3"
  local pids="" k
  for ((k = 0; k < J; k++)); do $SING -q "$3_$k.sing" > "$3_$k.out" 2>&1 & pids="$pids $!"; done
  for k in $pids; do wait "$k" || { echo "!! Singular failed"; exit 1; }; done
}
step $SP l6_orbits.py l6_orbits.json                      > l6_orbits.log
singular_level 6 l6_orbits.json L6
step $SP collect.py 6 l6_orbits.json L6 "$J" L6_surv.json  > L6_collect.log
step $SP join.py 7 L6_surv.json L6_surv.json L7_cand.json > L7_join.log
singular_level 7 L7_cand.json L7
step $SP collect.py 7 L7_cand.json L7 "$J" L7_surv.json   > L7_collect.log
step $SP join.py 8 L7_surv.json L6_surv.json L8_cand.json > L8_join.log
singular_level 8 L8_cand.json L8
step $SP collect.py 8 L8_cand.json L8 "$J" L8_surv.json   > L8_collect.log
step $SP final.py L8_surv.json                            > final8.log
# cross-check against the maximal four-distance sets: 9 points (Erdos-Fishburn's four classes), 10 (none)
step $SP join.py 9 L8_surv.json L6_surv.json L9_cand.json > L9_join.log
singular_level 9 L9_cand.json L9
step $SP collect.py 9 L9_cand.json L9 "$J" L9_surv.json   > L9_collect.log
step $SP final.py L9_surv.json                            > final9.log
step $SP join.py 10 L9_surv.json L6_surv.json L10_cand.json --expect-empty > L10_join.log
# positive controls; redundancy of the two-circle rule
step $SP controls.py L6_surv.json L7_surv.json L8_surv.json > controls.log
step $SP tc_check.py make "$J"
pids=""
for ((k = 0; k < J; k++)); do $SING -q "TC_$k.sing" > "TC_$k.out" 2>&1 & pids="$pids $!"; done
for k in $pids; do wait "$k" || { echo "!! Singular failed"; exit 1; }; done
step $SP tc_check.py summary "$J"                         > tc_check.log
echo "E84 DONE"
