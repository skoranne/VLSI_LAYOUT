#!/usr/bin/env bash
# Hierarchical Boolean engine regression (HPLAN H1-H5):
#   1. test_hier_engine: random DAGs (8 orientations, magnification, arrays, skewed lattices) x
#      {AND,OR,NOT,XOR} x AND owners/patching, flat XOR area == 0, shard-plan determinism
#   2. db_hierbool --verify on a synthetic hierarchical OASIS (two roots), every op
#   3. KLayout ground truth: flat KLayout op vs flattened hierarchical output, XOR empty
#   4. MAGPARSER `var hier_bool_run 1` CTR path (single-character and text operators, and a
#      90K-box result above the compaction threshold), ASSERT_ZERO against the flat op
#   5. optional: $HIERBOOL_EXTRA="file.oas A B top" (e.g. FFT16Complex16.oas 68/20 67/20 FFT16Complex16)
# Usage: run_hierbool_regression.sh [MAGPARSER.exe] [workdir]   exit 0 = pass
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DB=$(cd "$HERE/../.." && pwd)
EXE=${1:-$DB/../MAGPARSER.exe}
WD=${2:-$(mktemp -d -t hierbool.XXXXXX)}
KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
fail=0
"$DB/test_hier_engine" 300 7 > engine.log 2>&1 && tail -1 engine.log || { echo "FAIL test_hier_engine"; tail -5 engine.log; fail=1; }
"$KL" -b -r "$HERE/mk_hier_case.py" -rd out="$WD/hcase.oas" || exit 2
"$KL" -b -r "$HERE/mk_hier_big.py" -rd out="$WD/hbig.oas" || exit 2
check() {   # file A B top ops...
  local f=$1 a=$2 b=$3 top=$4; shift 4
  for op in "$@"; do
    "$DB/db_hierbool" --verify --json "$WD/plan_$op.json" "$f" "$WD/out_$op.oas" $op ${a/\//:} ${b/\//:} 100:0 > "hb_$op.log" 2>&1 \
      || { echo "FAIL db_hierbool $op rc=$?"; tail -3 "hb_$op.log"; fail=1; continue; }
    grep -h 'verify' "hb_$op.log"
    for t in $top; do
      "$KL" -b -r "$HERE/kl_hier_check.py" -rd inp="$f" -rd outp="$WD/out_$op.oas" -rd op=$op -rd a=$a -rd b=$b -rd o=100/0 -rd top=$t \
        | tee -a kl.log | grep -q ' OK$' || { echo "FAIL KLayout $op $t"; tail -1 kl.log; fail=1; }
    done
  done
}
check "$WD/hcase.oas" 1/0 2/0 "TOP TOP2" AND OR NOT XOR
grep -c ' OK$' kl.log | sed 's/^/KLayout XOR-clean checks: /'
if [ -x "$EXE" ]; then
  cat > hb.ctr <<CTR
program hierbool_regression
var temp_folder $WD/tmp/
var abort_on_assert_zero 1
decl design d = $WD/hcase.oas
decl design g = $WD/hbig.oas
decl memory f = nothing
decl memory h = nothing
var hier_bool_run 0
exec run f:and = d:1:0 * d:2:0
exec run f:not = d:1:0 @ d:2:0
exec run f:xor = d:1:0 ^ d:2:0
var hier_bool_run 1
exec run h:and = d:1:0 * d:2:0
exec run h:not = d:1:0 @ d:2:0
exec run h:xor = d:1:0 ^ d:2:0
exec run h:or2 = d:1:0 OR2 d:2:0
exec run h:xort = d:1:0 XOR d:2:0
exec run h:nott = d:1:0 NOT d:2:0
exec run h:big = g:1:0 * g:2:0
var hier_bool_run 0
exec run f:or2 = d:1:0 OR2 d:2:0
exec run f:big = g:1:0 * g:2:0
exec run f:d1 = f:and ^ h:and
exec run f:nothing = f:d1 ASSERT_ZERO f:nothing
exec run f:d2 = f:not ^ h:not
exec run f:nothing = f:d2 ASSERT_ZERO f:nothing
exec run f:d3 = f:xor ^ h:xor
exec run f:nothing = f:d3 ASSERT_ZERO f:nothing
exec run f:d4 = f:or2 ^ h:or2
exec run f:nothing = f:d4 ASSERT_ZERO f:nothing
exec run f:d5 = f:xor ^ h:xort
exec run f:nothing = f:d5 ASSERT_ZERO f:nothing
exec run f:d6 = f:not ^ h:nott
exec run f:nothing = f:d6 ASSERT_ZERO f:nothing
exec run f:d7 = f:big ^ h:big
exec run f:nothing = f:d7 ASSERT_ZERO f:nothing
# probe: h:big is nonempty, so this ASSERT_ZERO must report (abort level 1 only prints)
exec run f:nothing = h:big ASSERT_ZERO f:nothing
end
CTR
  mkdir -p tmp
  # stdout and stderr separately: the engine's stderr lines can split a stdout line mid-way
  "$EXE" hb.ctr 64 > mp.log 2> mp.err || { echo "FAIL MAGPARSER hier_bool_run CTR rc=$?"; tail -15 mp.log mp.err; fail=1; }
  n=$(grep -c 'hierarchical boolean applied' mp.log)
  nf=$(grep -c 'ASSERT_ZERO fail' mp.log)
  echo "MAGPARSER hier path applied $n/7, ASSERT_ZERO failures $nf (expected 1: the h:big nonempty probe)"
  [ "$n" = 7 ] || { echo "FAIL hier path not taken"; fail=1; }
  [ "$nf" = 1 ] || { echo "FAIL hier vs flat mismatch"; grep -B2 'ASSERT_ZERO fail' mp.log | head; fail=1; }
fi
if [ -n "${HIERBOOL_EXTRA:-}" ]; then
  set -- $HIERBOOL_EXTRA; check "$1" "$2" "$3" "$4" AND OR NOT XOR
fi
[ $fail = 0 ] && echo "PASS hierbool ($WD)" || echo "FAIL hierbool ($WD)"
exit $fail
