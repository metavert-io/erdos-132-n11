#!/usr/bin/env bash
# Second, separately written classification (augmentation + brute-force canonical forms, Cayley-Menger
# determinants with a Rabinowitsch saturation in Sage, no two-circle rule), then every rejection again
# with FLINT's Groebner engine (python-flint, independent of Singular).  Run in this folder after
# ../../E84/run.sh (compare.py reads its survivors).  Needs SAGE_PYTHON and PY (a Python with
# python-flint); JOBS = shards.
set -u
SP="${SAGE_PYTHON:?set SAGE_PYTHON}"; PY="${PY:?set PY}"; J="${JOBS:-2}"; E84="${E84_DIR:-../../E84}"
step() { "$@" || { echo "!! failed: $*" >&2; exit 1; }; }
par() {   # run "$@ k J" for k = 0..J-1 in parallel
  local pids="" k
  for ((k = 0; k < J; k++)); do "$@" "$k" "$J" > /dev/null & pids="$pids $!"; done
  for k in $pids; do wait "$k" || { echo "!! failed: $*"; exit 1; }; done
}
step $SP enum6.py lower                                    > e6_lower.log
par $SP enum6.py shard
step $SP enum6.py merge "$J"                               > e6_merge.log
par $SP l6test.py
step $SP l6test.py merge "$J"                              > e6_test.log
step $SP join2.py 7 e6_surv.json e6_surv.json e7_surv.json > e7.log
step $SP join2.py 8 e7_surv.json e6_surv.json e8_surv.json > e8.log
step $SP final2.py e8_surv.json                            > final2_8.log
step $SP join2.py 9 e8_surv.json e6_surv.json e9_surv.json > e9.log
step $SP final2.py e9_surv.json                            > final2_9.log
step $SP join2.py 10 e9_surv.json e6_surv.json e10_cand.json --no-test --expect-empty > e10.log
step $SP compare.py "$E84"                                 > compare.log
par $PY flint_check.py run
step $PY flint_check.py summary "$J"                       > flint.log
echo "E84_CM DONE"
