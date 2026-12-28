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
#   5. the choice of the path: a Boolean of hardly shared layers runs on the kept merged layers
#      (flat_kernel.cpp), or flat without them; the same cell placed more often and a large array
#      run hierarchically; all with the same region as the flat mode.  Selectors, checks and SIZE on
#      the kept merged layers likewise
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
"$DB/test_hier_oasout" 120 7 "$PWD" > oasout.log 2>&1 && tail -1 oasout.log || { echo "FAIL test_hier_oasout"; tail -5 oasout.log; fail=1; }
"$DB/test_flat_plan" 7 > plan.log 2>&1 && tail -1 plan.log || { echo "FAIL test_flat_plan"; tail -5 plan.log; fail=1; }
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
  # design, kernel setting HIERBOOL_KERNEL_<g> (- : default), operations, expected counts.
  # L: in an operation is the design that holds the results, for operations on results
  route() {
    local n=$1 g=$2 ops=$3 want=$4 l o e k=0 ex
    { echo "program hierroute"; echo "var temp_folder $WD/tmp/"; echo "var abort_on_assert_zero 1"; echo "var trs_enable 0"
      echo "decl hierdesign d = $WD/hroute_$n.oas"; echo "decl memory f = nothing"; echo "decl memory h = nothing"
      for v in 1 0; do echo "var hier_bool_run $v"; [ $v = 1 ] && l=h || l=f; k=0
        while IFS= read -r ex; do k=$((k+1)); echo "exec run $l:r$k = ${ex//L:/$l:}"; done <<< "$ops"; done
      for ((o=1;o<=k;++o)); do echo "exec run f:x$o = f:r$o ^ h:r$o"; echo "exec run f:nothing = f:x$o ASSERT_ZERO f:nothing"; done
      echo "exec run f:nothing = h:r1 ASSERT_ZERO f:nothing"; echo end; } > hr$n$g.ctr
    ( [ "$g" = - ] || export "HIERBOOL_KERNEL_$g"; "$EXE" hr$n$g.ctr 64 > hr$n$g.log 2> hr$n$g.err ) || { echo "FAIL route CTR $n rc=$?"; tail -5 hr$n$g.log hr$n$g.err; fail=1; }
    local a b c z
    c=$(grep -c '^\[flatkernel\] op=' hr$n$g.err); a=$(( $(grep -c 'hierarchical boolean applied' hr$n$g.log) - c ))
    b=$(grep -c 'hierarchical boolean fallback (rc= *3 )' hr$n$g.log); z=$(grep -c 'ASSERT_ZERO fail' hr$n$g.log)
    echo "route $n $g: merged layers $c, hierarchical $a, flat $b, ASSERT_ZERO failures $z (expected 1: the nonempty probe)"
    [ "$c $a $b $z" = "$want" ] || { echo "FAIL route $n: got $c $a $b $z, want $want"; fail=1; }
  }
  bools=$'d:1:0 * d:2:0\nd:1:0 + d:2:0\nd:1:0 ^ d:2:0\nd:1:0 @ d:2:0'
  others=$'d:1:0 POLY_INTERACT d:2:0\nd:2:0 POLY_INSIDE d:1:0\nd:2:0 POLY_CUT d:1:0\nd:1:0 POLY_AREA nothing 0.0 0.04\nd:2:0 POLY_NOT_RECT nothing\nd:1:0 DIM_WIDTH nothing 0.12\nd:1:0 DIM_SPACE nothing 0.12\nd:1:0 DIM_ENCLOSURE d:2:0 0.06\nd:1:0 SIZE nothing -0.02\nd:2:0 SIZE nothing 0.07'
  route x2 - "$bools" "4 0 0 1"
  route x2 GAIN=0 "$bools" "4 0 4 1"            # the plan gives up, the merged boxes take over
  route x2 MIN=1000000000 "$bools" "0 0 4 1"    # neither: the flat path
  route x9 - "$bools" "0 4 0 1"
  route array - "$bools" "0 4 0 1"
  route x2 - "$others" "10 0 0 1"
  chain=$'d:1:0 * d:2:0\nd:1:0 ! L:r1\nL:r2 SIZE nothing 0.03\nL:r3 * d:2:0\nL:r4 + L:r1\nL:r5 POLY_INTERACT d:2:0\nL:r5 ^ L:r3\nL:r6 SIZE nothing -0.02\nL:r8 POLY_AREA nothing 0.0 0.5\nL:r6 DIM_SPACE nothing 0.12\nL:r5 DIM_ENCLOSURE L:r1 0.06\nL:r5 POLY_PERIMETER nothing 0.0 2.0\nL:r7 POLY_EDGE_LENGTH nothing 0.0 0.2\nL:r5 POLY_INSIDE_EDGE L:r3\nL:r1 POLY_OVERLAPS L:r3'
  route x2 MIN=0 "$chain" "15 0 0 1"
fi
if [ -n "${HIERBOOL_EXTRA:-}" ]; then
  set -- $HIERBOOL_EXTRA; check "$1" "$2" "$3" "$4" AND OR NOT XOR
fi
[ $fail = 0 ] && echo "PASS hierbool ($WD)" || echo "FAIL hierbool ($WD)"
exit $fail
