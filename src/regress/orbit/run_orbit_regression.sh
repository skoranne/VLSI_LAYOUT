#!/usr/bin/env bash
# Orbit execution of Booleans and selectors on a flat stepped array (band_exec.f90 OrbitSelect), and
# the frame grid whose cuts follow the copies (CreateGrid aligned=.true.).  Four runs per seed:
#   plain     MAGPARSER_ORBIT unset                       results == KLayout
#   orbit     MAGPARSER_ORBIT=1                           results == KLayout, and every Boolean and
#                                                         the selector ran on one copy
#   compact   as orbit, operands held compact              results == KLayout (proof by compact codes)
#   unaligned MAGPARSER_ORBIT=1 MAGPARSER_GRID_ALIGN=0    results == KLayout (the proof may fail: reported)
# and one design in which one copy differs: no orbit may be taken, results == KLayout.
# Usage: run_orbit_regression.sh [MAGPARSER.exe] [workdir]   exit 0 = pass.  KLAYOUT: KLayout with Python.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=${1:-$HERE/../../MAGPARSER.exe}
WD=${2:-$(mktemp -d -t orbit.XXXXXX)}
KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
BAD=$PWD/failed; rm -f "$BAD"          # the runs are parallel: a failure leaves this file
echo "workdir: $WD"
fail=0
run() {   # name, then the environment
  local name=$1; shift
  mkdir -p $name
  cat > $name.ctr <<CTR
program orbit
var temp_folder $PWD/$name
var execution flat
decl design d = in.oas
decl memory m = nothing
exec run m:and = d:L1_D0 * d:L2_D0
exec oasout m:and $name/and.oas 10 0
exec run m:or = d:L1_D0 + d:L2_D0
exec oasout m:or $name/or.oas 11 0
exec run m:not = d:L1_D0 @ d:L2_D0
exec oasout m:not $name/not.oas 12 0
exec run m:xor = d:L1_D0 ^ d:L2_D0
exec oasout m:xor $name/xor.oas 13 0
exec run m:sel = d:L1_D0 INTERACT d:L2_D0
exec oasout m:sel $name/sel.oas 14 0
exec run m:chain = m:and + m:not
exec oasout m:chain $name/chain.oas 15 0
end
CTR
  if ! env "$@" "$EXE" $name.ctr 16 > $name.log 2>&1; then echo "FAIL $name: MAGPARSER"; grep -E "ERROR|rror" $name.log | tail -3; touch "$BAD"; return; fi
  local ref=""; [ "$name" = orbit ] && [ -s plain/chain.oas ] && ref="-rd REF=plain"
  if "$KL" -b -r "$HERE/chk_orbit.py" -rd IN=in.oas -rd DIR=$name $ref > $name.chk 2>&1; then :; else echo "FAIL $name: results differ from KLayout"; tail -8 $name.chk; touch "$BAD"; fi
}
one_seed() {
  local seed=$1 nb ns na nu
  mkdir -p s$seed; cd s$seed || exit 2
  "$KL" -b -r "$HERE/gen_orbit_input.py" -rd OUT=in.oas -rd SEED=$seed -rd N=1200 > gen.log 2>&1 || { echo "FAIL generator"; tail -3 gen.log; touch "$BAD"; exit 2; }
  run plain     MAGPARSER_ORBIT=0          # first: the reference of the selector run
  run orbit     MAGPARSER_ORBIT=1 MAGPARSER_ORBIT_MIN_BOXES=1 &
  run compact   MAGPARSER_ORBIT=1 MAGPARSER_ORBIT_MIN_BOXES=1 MAGPARSER_COMPACT_LAYERS=1 MAGPARSER_COMPACT_BUDGET_GB=0 &
  run unaligned MAGPARSER_ORBIT=1 MAGPARSER_ORBIT_MIN_BOXES=1 MAGPARSER_GRID_ALIGN=0 &
  wait
  nb=$(grep -c "INFO: orbit boolean cells=4x3" orbit.log); ns=$(grep -c "INFO: orbit select cells=4x3" orbit.log)
  na=$(grep -c "INFO: orbit .* not applicable" orbit.log); nu=$(grep -c "INFO: orbit .* not applicable" unaligned.log)
  if [ "$nb" -ge 4 ] && [ "$ns" -ge 1 ]; then echo "seed $seed: $nb Booleans and $ns selector on one copy of 12, results == KLayout in all four runs; without aligned cuts $nu of them fall back"
  else echo "FAIL seed $seed: orbit taken for $nb Booleans and $ns selectors ($na not applicable)"; grep "INFO: orbit" orbit.log | head -6; touch "$BAD"; fi
  cd ..
}
one_odd() {
mkdir -p odd; cd odd || exit 2
"$KL" -b -r "$HERE/gen_orbit_input.py" -rd OUT=in.oas -rd SEED=5 -rd N=1200 -rd ODD=1 > gen.log 2>&1 || { echo "FAIL generator"; touch "$BAD"; exit 2; }
run orbit MAGPARSER_ORBIT=1 MAGPARSER_ORBIT_MIN_BOXES=1
if grep -q "INFO: orbit .* cells=" orbit.log; then echo "FAIL odd copy: an orbit was taken"; touch "$BAD"; else echo "odd copy: no orbit taken ($(grep -c 'not applicable' orbit.log) refusals), results == KLayout"; fi
cd ..
}
(one_seed 1) & (one_seed 2) & (one_odd) & wait
[ -e "$BAD" ] && fail=1
[ $fail -eq 0 ] && echo "ORBIT REGRESSION PASSED" || echo "ORBIT REGRESSION FAILED"
exit $fail
