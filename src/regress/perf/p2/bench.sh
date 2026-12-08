#!/usr/bin/env bash
# File   : bench.sh
# Purpose: P2 memory / time benchmark of one CTR run with a MemAvailable watchdog.
#   bench.sh MAGPARSER.exe DESIGN.oas A B BAND TAG OUTDIR   (A, B layer names, e.g. 1:0 2:0;
#   BAND = target edges per band, 0 = one pass, none = load only)
# Env passes through (MAGPARSER_AA_COMPACT, MAGPARSER_COMPACT_BUDGET_GB, ...). Writes
# OUTDIR/TAG.log and prints one line: TAG band=.. wall=.. maxrss_kb=.. traps(o,x).
# The run is killed when MemAvailable drops below P2_MEM_FLOOR_GB (default 30).
set -u
MP=$1; DES=$2; A=$3; B=$4; BAND=$5; TAG=$6; OUT=$7
HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT/work_$TAG"
sed -e "s#@WORK@#$OUT/work_$TAG#g" -e "s#@DESIGN@#$DES#g" -e "s#@A@#$A#g" -e "s#@B@#$B#g" -e "s#@BAND@#$BAND#g" \
    "$HERE/bench.ctr.in" > "$OUT/$TAG.ctr"
# BAND=none: load only (the resident baseline the operations' peak is measured against)
[ "$BAND" = none ] && sed -i -e '/^exec run/d' -e 's/^var anyangle_band none$//' "$OUT/$TAG.ctr"
( cd "$(dirname "$MP")" && MAGPARSER_GPU_MEM_BUDGET=${MAGPARSER_GPU_MEM_BUDGET:-2} MAGPARSER_AA_PROFILE=1 \
  /usr/bin/time -v "$MP" "$OUT/$TAG.ctr" 64 ) > "$OUT/$TAG.log" 2>&1 &
pid=$!
floor=$(( ${P2_MEM_FLOOR_GB:-30} * 1024 * 1024 ))
while kill -0 $pid 2> /dev/null; do
  av=$(awk '/MemAvailable/{print $2}' /proc/meminfo)
  if [ "$av" -lt "$floor" ]; then
    echo "WATCHDOG: MemAvailable ${av} kB < floor, killing $pid" >> "$OUT/$TAG.log"
    for c in $(pgrep -P $pid); do pkill -P "$c" 2> /dev/null; kill "$c" 2> /dev/null; done
    kill $pid 2> /dev/null
  fi
  sleep 1
done
wait $pid
rc=$?
wall=$(grep 'Elapsed (wall' "$OUT/$TAG.log" | awk '{print $NF}')
rss=$(grep 'Maximum resident' "$OUT/$TAG.log" | awk '{print $NF}')
tr=$(grep -o 'trapezoids=[0-9]*' "$OUT/$TAG.log" | tail -2 | tr '\n' ' ')
ops=$(grep -E '^INFO: anyangle op=' "$OUT/$TAG.log" | sed -e 's/.*(\(.*\) s)/\1/' | tr '\n' ' ')
echo "$TAG band=$BAND rc=$rc wall=$wall maxrss_kb=$rss op_s=[ $ops] $tr"
rm -rf "$OUT/work_$TAG"
