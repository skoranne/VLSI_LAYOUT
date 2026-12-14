#!/bin/bash
# PIC regression: REGION CTR + all-angle region library + router, all against KLayout.
#
#   run_pic_regression.sh [WORKDIR] [--quick]
#
# Needs src/MAGPARSER.exe (make -f Makefile.nvf all), src/libmagpic.so
# (make -f Makefile.nvf libmagpic.so), src/db/db_picroute (make -C src/db) and a klayout with
# Python (KLAYOUT=... to override). --quick skips the 1024-route KLayout check.
# Exit status: number of failed steps.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$HERE/../.." && pwd)
WORK=${1:-$(mktemp -d /tmp/pic_regress_XXXXXX)}
QUICK=0
for a in "$@"; do [ "$a" = "--quick" ] && QUICK=1; done
KL=${KLAYOUT:-klayout}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
mkdir -p "$WORK"
fails=0
step() { echo "=== $*"; }
result() { if [ "$1" = 0 ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails+1)); fi; }

# ---- 1. REGION statements in CTR (MAGPARSER), self-checking + source digests
step "REGION CTR"
cp "$HERE/ctr/region_pic.ctr" "$WORK/"
(cd "$WORK" && $KL -b -r "$HERE/gen_pic_layout.py" -rd out="$WORK/pic_test.oas" > gen.log 2>&1)
(cd "$WORK" && MAGPARSER_LAYER_DIGEST=1 "$SRC/MAGPARSER.exe" region_pic.ctr 64 > region_pic.log 2> region_pic.err)
rc=$?
result $rc "MAGPARSER region_pic.ctr (ASSERT_ZERO/ASSERT_THIN self checks)"
d=$(grep -o "layer=region:MTL_\(wg0\|wgend\|ht0\|htend\) traps=[0-9]* hsum=[0-9]*" "$WORK/region_pic.log" | sed 's/.*MTL_//')
w0=$(echo "$d" | awk '$1=="wg0"{print $3}'); we=$(echo "$d" | awk '$1=="wgend"{print $3}')
h0=$(echo "$d" | awk '$1=="ht0"{print $3}'); he=$(echo "$d" | awk '$1=="htend"{print $3}')
echo "source digests: wg $w0 -> $we, ht $h0 -> $he"
[ -n "$w0" ] && [ "$w0" = "$we" ] && [ -n "$h0" ] && [ "$h0" = "$he" ]
result $? "source digests unchanged"
$KL -b -r "$HERE/kl_region_ctr_check.py" -rd dir="$WORK" > "$WORK/kl_ctr.log" 2>&1
grep "CTRCHECK" "$WORK/kl_ctr.log"
grep -q "CTRCHECK RESULT PASS" "$WORK/kl_ctr.log"; result $? "REGION outputs vs KLayout"

# ---- 2. region library (libmagpic.so, mpr_*) on photonic geometry vs KLayout
step "region library"
(cd "$WORK" && $KL -b -r "$HERE/kl_region_check.py" -rd dir="$HERE" > kl_region.log 2>&1)
grep "REGION" "$WORK/kl_region.log" | grep -v identity
grep -q "REGION RESULT PASS" "$WORK/kl_region.log"; result $? "mpr_* Booleans/sizing vs KLayout"

# ---- 3. router
step "router"
python3 "$HERE/gen_specs.py" "$WORK"
R="$SRC/db/db_picroute"
for c in "route_cases 1 2000 498" "route_euler 1 2000 498" "route_tapered 1 2000 498" "route_electrical 2 2000 1498"; do
  set -- $c
  "$R" "$WORK/$1.spec" -o "$WORK/$1.oas" -cells > "$WORK/$1.log" 2>&1
  r1=$?
  $KL -b -r "$HERE/kl_route_check.py" -rd file="$WORK/$1.oas" -rd layer=$2 -rd space=$3 -rd width=$4 > "$WORK/$1.kl.log" 2>&1
  grep -q "KLCHECK RESULT PASS" "$WORK/$1.kl.log"
  r2=$?
  head -1 "$WORK/$1.log"
  result $((r1 + r2)) "route $1 (KLayout overlap/space/width)"
done
if [ $QUICK = 0 ]; then
  "$R" "$WORK/bench_small.spec" -o "$WORK/bench_small.oas" -cells -threads 8 > "$WORK/bench_small.log" 2>&1
  $KL -b -r "$HERE/kl_route_check.py" -rd file="$WORK/bench_small.oas" -rd layer=1 -rd space=2000 -rd width=498 > "$WORK/bench_small.kl.log" 2>&1
  grep -q "KLCHECK RESULT PASS" "$WORK/bench_small.kl.log"; result $? "bench_small 1024 routes (KLayout)"
fi
# identical output: 1 vs 8 threads, Euler memo on vs off
for b in bench_large bench_euler; do
  a=$("$R" "$WORK/$b.spec" -threads 1 -digest -bench | grep digest)
  c=$("$R" "$WORK/$b.spec" -threads 8 -digest -bench | grep digest)
  e=$(PIC_ROUTE_NOCACHE=1 "$R" "$WORK/$b.spec" -threads 8 -digest | grep digest)
  echo "$b 1T: $a"; echo "$b 8T: $c"; echo "$b nocache: $e"
  [ -n "$a" ] && [ "$a" = "$c" ] && [ "$a" = "$e" ]; result $? "$b digest identical (threads, cache)"
done
echo "PIC REGRESSION failures=$fails (work dir $WORK)"
exit $fails
