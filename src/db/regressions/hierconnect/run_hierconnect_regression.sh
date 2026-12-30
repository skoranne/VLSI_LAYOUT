#!/usr/bin/env bash
# Hierarchical CONNECT regression (polygons and nets over the cells of a file, db/hier_connect.cpp):
#   1. test_hier_connect: random DAGs against a flat union-find and a pixel oracle; the numbers do
#      not depend on the thread count; two mutations of the engine must be caught
#   2. random hierarchical OASIS files (KLayout writes them and flattens them; arrays, skew
#      lattices, all orientations, two top cells): db_hierconnect == pixel reference (numpy/scipy
#      on KLayout's flat boxes), and --verify (flat union-find, both partitions)
#   3. MAGPARSER: CONNECT in the modes hier, flat and check gives the reference counts, and the
#      NET_ID of every polygon (exec propdump) is the same in the hierarchical and the flat mode
#   4. arrays (mk_array_case.py): a 64 x 48 and a 2048 x 2048 memory-like array give the closed-form
#      net count; the small one also with --verify, folded and not, and in MAGPARSER's check mode
#   5. optional: $HIERCONNECT_EXTRA="file.oas L:D L:D L:D ..." through db_hierconnect --verify
# Usage: run_hierconnect_regression.sh [MAGPARSER.exe] [workdir]   exit 0 = pass
# KLAYOUT: a KLayout with Python (default klayout); without it steps 2 and 3 are skipped.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DB=$(cd "$HERE/../.." && pwd)
EXE=${1:-$DB/../MAGPARSER.exe}
WD=${2:-$(mktemp -d -t hierconnect.XXXXXX)}
KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
echo "workdir: $WD"
fail=0
T="$DB/test_hier_connect"
"$T" 300 7 > unit.log 2>&1 && tail -1 unit.log || { echo "FAIL test_hier_connect"; tail -5 unit.log; fail=1; }
a=$(HIERBOOL_THREADS=1 "$T" 120 3 | sed 's/.*ids //'); b=$(HIERBOOL_THREADS=7 "$T" 120 3 | sed 's/.*ids //')
if [ -n "$a" ] && [ "$a" = "$b" ]; then echo "numbers independent of the thread count: $a"; else echo "FAIL numbers depend on the thread count: '$a' '$b'"; fail=1; fi
for m in 1 2 3; do
  if HIERNET_MUTATE=$m "$T" 60 7 > mut$m.log 2>&1; then echo "FAIL mutation $m not caught"; fail=1; else echo "mutation $m caught"; fi
done
if ! "$KL" -v > /dev/null 2>&1; then echo "KLayout ($KL) not found: steps 2 and 3 skipped"; [ $fail -eq 0 ] && echo "HIERCONNECT REGRESSION PASSED (unit tests only)"; exit $fail; fi
for seed in 1 2 3 4 5 6; do
  two=$(( seed % 3 == 0 ))
  if ! "$KL" -b -r "$HERE/mk_hiernet_case.py" -rd OUT=c$seed.oas -rd BOXES=c$seed.txt -rd SEED=$seed -rd TWO=$two > gen$seed.log 2>&1; then echo "FAIL generator seed $seed"; tail -3 gen$seed.log; fail=1; continue; fi
  ref=$(python3 "$HERE/ref_nets.py" c$seed.txt) || { echo "FAIL reference seed $seed"; fail=1; continue; }
  rp=$(echo "$ref" | sed 's/.*polygons=\([0-9]*\).*/\1/'); rn=$(echo "$ref" | sed 's/.*nets=\([0-9]*\).*/\1/')
  out=$("$DB/db_hierconnect" c$seed.oas 1:0 2:0 3:0 4:0 5:0 --verify 2> hc$seed.err)
  if echo "$out" | grep -q "^nets=$rn polygons=$rp " && echo "$out" | grep -q "^verify: PASS"; then
    echo "seed $seed: db_hierconnect == pixel reference ($ref), verify PASS"
  else
    echo "FAIL seed $seed: reference $ref, db_hierconnect: $(echo "$out" | head -1), $(echo "$out" | grep verify)"; fail=1
  fi
  for k in 1 2 3 4 5; do     # every member alone: the polygons of that layer
    want=$(echo "$ref" | sed "s/.* p$k=\([0-9]*\).*/\1/")
    got=$("$DB/db_hierconnect" c$seed.oas $k:0 2>/dev/null | sed -n 's/^nets=\([0-9]*\) .*/\1/p')
    [ "$got" = "$want" ] || { echo "FAIL seed $seed: layer $k polygons $got, reference $want"; fail=1; }
  done
  if [ -x "$EXE" ]; then
    for mode in hier flat check; do
      cat > m${seed}_$mode.ctr <<CTR
program hiernet
var temp_folder $WD
var connect $mode
decl design d = c$seed.oas
decl memory o = nothing
CONNECT d:L1_0 d:L2_0 d:L3_0 d:L4_0 d:L5_0
PROPERTY:NET = d:L1_0 FASCL [ (id) NET = NET_ID(id) ] o:nothing
exec propdump d:L1_0 m${seed}_${mode}_1.csv
PROPERTY:NET = d:L3_0 FASCL [ (id) NET = NET_ID(id) ] o:nothing
exec propdump d:L3_0 m${seed}_${mode}_3.csv
PROPERTY:NET = d:L5_0 FASCL [ (id) NET = NET_ID(id) ] o:nothing
exec propdump d:L5_0 m${seed}_${mode}_5.csv
exec netinfo d:L4_0
end
CTR
      if ! "$EXE" m${seed}_$mode.ctr 16 > m${seed}_$mode.log 2>&1; then echo "FAIL seed $seed: MAGPARSER mode $mode"; grep -E "ERROR|check" m${seed}_$mode.log | tail -3; fail=1; continue; fi
      grep -q "^CONNECT #1: layers=5 polygons=$rp .*nets=$rn " m${seed}_$mode.log || { echo "FAIL seed $seed mode $mode: $(grep '^CONNECT #1: layers' m${seed}_$mode.log | head -1), reference $ref"; fail=1; }
    done
    grep -q "^CONNECT #1: layers=5 .* hierarchical cells=" m${seed}_hier.log || { echo "FAIL seed $seed: the hier mode did not run hierarchically"; fail=1; }
    grep -q "check PASS" m${seed}_check.log || { echo "FAIL seed $seed: no check PASS"; fail=1; }
    for k in 1 3 5; do
      cmp -s m${seed}_hier_$k.csv m${seed}_flat_$k.csv && [ -s m${seed}_hier_$k.csv ] || { echo "FAIL seed $seed: NET_ID of layer $k differs between hier and flat"; fail=1; }
    done
    echo "seed $seed: MAGPARSER hier / flat / check agree, NET_ID tables identical"
  fi
done
# arrays: a memory-like array with a closed-form net count; folded into halves (default) and not
for dims in "64 48" "2048 2048"; do
  set -- $dims
  exp=$("$KL" -b -r "$HERE/mk_array_case.py" -rd OUT=arr$1.oas -rd NX=$1 -rd NY=$2 2>/dev/null | sed -n 's/^expect nets=//p')
  got=$("$DB/db_hierconnect" arr$1.oas 1:0 2:0 3:0 4:0 5:0 | sed -n 's/^nets=\([0-9]*\) .*/\1/p')
  if [ -n "$exp" ] && [ "$got" = "$exp" ]; then echo "array $1 x $2: $got nets, the closed form"; else echo "FAIL array $1 x $2: $got nets, closed form $exp"; fail=1; fi
done
for f in 0 2 8; do
  HIERNET_FOLD=$f "$DB/db_hierconnect" arr64.oas 1:0 2:0 3:0 4:0 5:0 --verify > arrf$f.log 2>&1 && grep -q "^verify: PASS" arrf$f.log && grep -q "^nets=6256 " arrf$f.log || { echo "FAIL array 64 x 48 with HIERNET_FOLD=$f"; tail -2 arrf$f.log; fail=1; }
done
HIERNET_SPLIT=0 "$DB/db_hierconnect" arr64.oas 1:0 2:0 3:0 4:0 5:0 --verify | grep -q "^verify: PASS" || { echo "FAIL array 64 x 48 with HIERNET_SPLIT=0"; fail=1; }
echo "array 64 x 48: verify PASS folded, not folded, without pair splitting"
if [ -x "$EXE" ]; then
  printf 'program arr\nvar temp_folder %s\nvar connect check\ndecl design d = arr64.oas\nCONNECT d:L1_0 d:L2_0 d:L3_0 d:L4_0 d:L5_0\nend\n' "$WD" > arr_check.ctr
  "$EXE" arr_check.ctr 16 > arr_check.log 2>&1 && grep -q "check PASS" arr_check.log && grep -q "nets=6256 " arr_check.log && echo "array 64 x 48: MAGPARSER check PASS" || { echo "FAIL array 64 x 48: MAGPARSER check"; grep -E "ERROR|CONNECT" arr_check.log | tail -3; fail=1; }
fi
if [ -n "${HIERCONNECT_EXTRA:-}" ]; then
  # shellcheck disable=SC2086
  "$DB/db_hierconnect" $HIERCONNECT_EXTRA --verify > extra.log 2>&1 && grep -E "^nets=|^verify" extra.log || { echo "FAIL extra: $HIERCONNECT_EXTRA"; tail -3 extra.log; fail=1; }
fi
[ $fail -eq 0 ] && echo "HIERCONNECT REGRESSION PASSED" || echo "HIERCONNECT REGRESSION FAILED"
exit $fail
