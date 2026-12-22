#!/usr/bin/env bash
# Virtual multi-column multibeam mask writer: tests, regression and (optionally) the full runs.
# Usage: run_ebeamwriter.sh [--out DIR] [--mutations] [--legacy] [--full]
#   default      unit tests + golden regression
#   --mutations  also mutations.jl (every deliberate bug must be caught by the unit tests)
#   --legacy     also legacy/check_legacy_tools.sh (db_multibeam_writer default mode and
#                ebeam_mc legacy mode byte-identical to master)
#   --full       also run_plate.jl, run_physics.jl, run_pec.jl, make_plots.jl (needs data/rubik_met1.rects,
#                see README "Input"; ~1 h on 10 threads)
# Env: JULIA (julia), THREADS (4).  Exit status = number of failed stages.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
JULIA=${JULIA:-julia}; THREADS=${THREADS:-4}
OUT=/tmp/ebeamwriter_regress; MUT=0; LEG=0; FULL=0
while [ $# -gt 0 ]; do
  case "$1" in
    --out) OUT=$2; shift ;;
    --mutations) MUT=1 ;;
    --legacy) LEG=1 ;;
    --full) FULL=1 ;;
    *) echo "unknown argument $1"; exit 2 ;;
  esac; shift
done
mkdir -p "$OUT"; fails=0
J=("$JULIA" --startup-file=no --project="$HERE" -t "$THREADS")
stage() {
  local name=$1; shift
  echo "== $name =="
  "$@" > "$OUT/$name.log" 2>&1; local rc=$?
  if [ $rc -eq 0 ]; then echo "[PASS] $name"; else echo "[FAIL] $name (rc=$rc, log $OUT/$name.log)"; tail -15 "$OUT/$name.log" | sed 's/^/  /'; fails=$((fails+1)); fi
}
stage instantiate "$JULIA" --startup-file=no --project="$HERE" -e 'using Pkg; Pkg.instantiate()'
stage unit_tests "${J[@]}" "$HERE/test_ebeamwriter.jl"
grep -E "^Test Summary|^EbeamWriter" "$OUT/unit_tests.log"
stage golden "${J[@]}" "$HERE/regress_ebeamwriter.jl"
grep -E "checks passed|^FAIL" "$OUT/golden.log"
[ $MUT = 1 ] && { stage mutations "$JULIA" --startup-file=no --project="$HERE" "$HERE/mutations.jl" --jobs 6; grep -E "KILLED|SURVIVED|mutations:" "$OUT/mutations.log"; }
[ $LEG = 1 ] && stage legacy_identity "$HERE/legacy/check_legacy_tools.sh" "$OUT/legacy"
if [ $FULL = 1 ]; then
  stage plate "${J[@]}" "$HERE/run_plate.jl"
  stage physics "${J[@]}" "$HERE/run_physics.jl"
  stage pec "${J[@]}" "$HERE/run_pec.jl"
  stage plots "$JULIA" --startup-file=no --project="$HERE" "$HERE/make_plots.jl"
fi
echo "== ebeam_writer: $fails failed stage(s) ($OUT) =="
exit $fails
