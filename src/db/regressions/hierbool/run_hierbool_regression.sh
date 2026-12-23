#!/usr/bin/env bash
# Hierarchical Boolean engine regression (HPLAN H1-H5, H10):
#   1. test_hier_min (the default engine, minimal promotion): Booleans vs flat on random DAGs,
#      promoted set == Lean conflict set, variant sharing; test_hier_engine (the context-variant
#      engine): random DAGs x {AND,OR,NOT,XOR} x AND owners/patching, shard-plan determinism
#   2. db_hierbool --verify on a synthetic hierarchical OASIS (two roots), every op, with BOTH
#      engines (default, and the context-variant engine selected by --json)
#   3. KLayout ground truth for both: flat KLayout op vs flattened hierarchical output, XOR empty
#   4. MAGPARSER `var hier_bool_run 1` CTR path (single-character and text operators, and a
#      90K-box result above the compaction threshold), ASSERT_ZERO against the flat op
#   5. the choice of the path: a Boolean of hardly shared layers runs flat, the same cell placed
#      more often and a large array run hierarchically, all with the same region as the forced other path
#   6. optional: $HIERBOOL_EXTRA="file.oas A B top" (e.g. FFT16Complex16.oas 68/20 67/20 FFT16Complex16)
# Usage: run_hierbool_regression.sh [MAGPARSER.exe] [workdir]   exit 0 = pass
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DB=$(cd "$HERE/../.." && pwd)
EXE=${1:-$DB/../MAGPARSER.exe}
WD=${2:-$(mktemp -d -t hierbool.XXXXXX)}
KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
fail=0
"$DB/test_hier_min" 300 7 > min.log 2>&1 && tail -1 min.log || { echo "FAIL test_hier_min"; tail -5 min.log; fail=1; }
if HB_TOPO_MUTATE=2 "$DB/test_hier_min" 60 7 > mut.log 2>&1; then echo "FAIL mutation HB_TOPO_MUTATE=2 (no B conflicts) not caught"; fail=1; else echo "mutation HB_TOPO_MUTATE=2 caught: $(tail -1 mut.log)"; fi
"$DB/test_hier_flat" 7 > flat.log 2>&1 && tail -1 flat.log || { echo "FAIL test_hier_flat"; tail -5 flat.log; fail=1; }
"$DB/test_hier_engine" 300 7 > engine.log 2>&1 && tail -1 engine.log || { echo "FAIL test_hier_engine"; tail -5 engine.log; fail=1; }
"$KL" -b -r "$HERE/mk_hier_case.py" -rd out="$WD/hcase.oas" || exit 2
"$KL" -b -r "$HERE/mk_hier_big.py" -rd out="$WD/hbig.oas" || exit 2
check() {   # file A B top ops...
  local f=$1 a=$2 b=$3 top=$4; shift 4
  for op in "$@"; do
    # default engine (minimal promotion), then the context-variant engine (--json selects it)
    "$DB/db_hierbool" --verify "$f" "$WD/out_$op.oas" $op ${a/\//:} ${b/\//:} 100:0 > "hb_$op.log" 2>&1 \
      || { echo "FAIL db_hierbool $op rc=$?"; tail -3 "hb_$op.log"; fail=1; continue; }
    grep -q 'spliced' "hb_$op.log" || { echo "FAIL $op did not run the minimal-promotion engine"; fail=1; }
    "$DB/db_hierbool" --verify --json "$WD/plan_$op.json" "$f" "$WD/outc_$op.oas" $op ${a/\//:} ${b/\//:} 100:0 > "hbc_$op.log" 2>&1 \
      || { echo "FAIL db_hierbool (context engine) $op rc=$?"; tail -3 "hbc_$op.log"; fail=1; continue; }
    grep -h 'verify' "hb_$op.log" "hbc_$op.log"
    for t in $top; do
      for o in out outc; do
        "$KL" -b -r "$HERE/kl_hier_check.py" -rd inp="$f" -rd outp="$WD/${o}_$op.oas" -rd op=$op -rd a=$a -rd b=$b -rd o=100/0 -rd top=$t \
          | tee -a kl.log | grep -q ' OK$' || { echo "FAIL KLayout $op $t ($o)"; tail -1 kl.log; fail=1; }
      done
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
if [ -x "$EXE" ]; then
  "$KL" -b -r "$HERE/mk_hier_route.py" -rd out="$WD" || exit 2
  for n in x2 x9 array; do
    { echo "program hierroute"; echo "var temp_folder $WD/tmp/"; echo "var abort_on_assert_zero 1"; echo "var trs_enable 0"
      echo "decl hierdesign d = $WD/hroute_$n.oas"; echo "decl memory f = nothing"; echo "decl memory h = nothing"
      for v in 1 0; do echo "var hier_bool_run $v"; [ $v = 1 ] && l=h || l=f
        echo "exec run $l:and = d:1:0 * d:2:0"; echo "exec run $l:or = d:1:0 + d:2:0"; echo "exec run $l:xor = d:1:0 ^ d:2:0"; echo "exec run $l:not = d:1:0 @ d:2:0"; done
      for o in and or xor not; do echo "exec run f:d$o = f:$o ^ h:$o"; echo "exec run f:nothing = f:d$o ASSERT_ZERO f:nothing"; done
      echo "exec run f:nothing = h:and ASSERT_ZERO f:nothing"; echo end; } > hr$n.ctr
    "$EXE" hr$n.ctr 64 > hr$n.log 2> hr$n.err || { echo "FAIL route CTR $n rc=$?"; tail -5 hr$n.log hr$n.err; fail=1; }
    a=$(grep -c 'hierarchical boolean applied' hr$n.log); b=$(grep -c 'hierarchical boolean fallback (rc= *3 )' hr$n.log); z=$(grep -c 'ASSERT_ZERO fail' hr$n.log)
    echo "route $n: hierarchical $a, flat $b, ASSERT_ZERO failures $z (expected 1: the nonempty probe)"
    [ $n = x2 ] && want="0 4 1" || want="4 0 1"
    [ "$a $b $z" = "$want" ] || { echo "FAIL route $n: got $a $b $z, want $want"; fail=1; }
  done
fi
if [ -n "${HIERBOOL_EXTRA:-}" ]; then
  set -- $HIERBOOL_EXTRA; check "$1" "$2" "$3" "$4" AND OR NOT XOR
fi
[ $fail = 0 ] && echo "PASS hierbool ($WD)" || echo "FAIL hierbool ($WD)"
exit $fail
