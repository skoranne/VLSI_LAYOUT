#!/usr/bin/env bash
# Load benchmark for `decl design` (perf P5): wall time and true peak RSS of loading a design,
# base vs new binary, interleaved, median of REPS runs.
#
#   bash regress/perf/p5/bench_load.sh BASE_MAGPARSER NEW_MAGPARSER [REPS] [DESIGN...]
#
# Default designs: SDT16S_R000.oas (14.3M flat boxes), MW_R000.oas (74.8M), NV_NVDLA_top.gds (90.3M).
# Peak RSS is sampled from /proc/PID/status every 50 ms: MAGPARSER resets the kernel high-water
# mark (/proc/self/clear_refs), so /usr/bin/time and VmHWM under-report it.
# Safety (shared machine): the run is killed when its RSS exceeds LIMIT_KB (default 6.5 GB) or
# MemAvailable falls below FLOOR_KB (default 30 GB); a floor kill waits and retries.
# The loaded layer table (name, box count) and design extent of base and new are compared (they
# must be identical); the load phases (MAGPARSER_PHASE_TIMERS) are kept in WORK/*.log.
set -u
BASE=$(readlink -f "$1"); NEW=$(readlink -f "$2"); REPS=${3:-3}; shift 2; [ $# -gt 0 ] && shift
DESIGNS=("$@")
[ ${#DESIGNS[@]} -eq 0 ] && DESIGNS=(
  /scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/ROTATION/SDT16S_R000.oas
  /scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/ROTATION/MW_R000.oas
  /scratch1/skoranne/LARGE_DESIGNS/NV_NVDLA_top_out/NV_NVDLA_top.gds)
LIMIT_KB=${LIMIT_KB:-6500000}; FLOOR_KB=${FLOOR_KB:-30000000}
WORK=${WORK:-${TMPDIR:-/tmp}/p5_bench_$$}; mkdir -p "$WORK"; WORK=$(readlink -f "$WORK")
export MAGPARSER_PHASE_TIMERS=1 MAGPARSER_GPU_MEM_BUDGET=${MAGPARSER_GPU_MEM_BUDGET:-2}

avail() { awk '/MemAvailable/{print $2}' /proc/meminfo; }
waitmem() { until [ "$(avail)" -ge $((FLOOR_KB + 4000000)) ]; do sleep 5; done; }

run1() {   # run1 BIN FILE LOG -> "wall_s peak_kb"
    local bin=$1 file=$2 log=$3 t; t=$(mktemp -d "$WORK/run.XXXX")
    printf 'program LOADBENCH\nvar temp_folder %s/\nvar temporary_layers 2\ndecl design d1 = %s\n' "$t" "$file" > "$t/load.ctr"
    for try in 1 2 3 4 5 6; do
        waitmem
        local t0 floor=0 maxr=0 r a p
        t0=$(date +%s%N)
        ( cd "$t" && exec "$bin" "$t/load.ctr" 64 ) > "$log" 2>&1 &
        p=$!
        while kill -0 $p 2>/dev/null; do
            r=$(awk '/VmRSS/{print $2}' /proc/$p/status 2>/dev/null); a=$(avail)
            if [ -n "$r" ] && [ "$r" -gt "$maxr" ]; then maxr=$r; fi
            if [ -n "$r" ] && [ "$r" -gt "$LIMIT_KB" ]; then echo "WATCHDOG rss=$r" >> "$log"; kill -9 $p; fi
            if [ "$a" -lt "$FLOOR_KB" ]; then floor=1; kill -9 $p 2>/dev/null; fi
            sleep 0.05
        done
        wait $p
        [ $floor = 1 ] && { echo "  (memory floor, retry)" >&2; continue; }
        echo "$(( ($(date +%s%N) - t0) / 1000000 )) $maxr"
        break
    done
    rm -rf "$t"
}
median() { sort -n | awk '{a[NR]=$1} END{print (NR%2)?a[(NR+1)/2]:(a[NR/2]+a[NR/2+1])/2}'; }
# loaded layers (name, box count) and the design extent: must be identical for base and new
digests() { grep -E '^  Layer [0-9]+: |Box: \[' "$1" | sed 's/ time=.*//; s/[[:space:]]\+/ /g'; }

printf '%-22s %10s %10s %10s %10s %8s %s\n' design base_s new_s base_MB new_MB load digests
fails=0
for f in "${DESIGNS[@]}"; do
    [ -f "$f" ] || { echo "skip (missing) $f"; continue; }
    d=$(basename "$f"); : > "$WORK/$d.base.txt"; : > "$WORK/$d.new.txt"; la=""
    for i in $(seq 1 "$REPS"); do
        la="$la $(cut -d' ' -f1 /proc/loadavg)"
        run1 "$BASE" "$f" "$WORK/$d.base.$i.log" >> "$WORK/$d.base.txt"
        run1 "$NEW"  "$f" "$WORK/$d.new.$i.log"  >> "$WORK/$d.new.txt"
    done
    same=same
    cmp -s <(digests "$WORK/$d.base.1.log") <(digests "$WORK/$d.new.1.log") || { same=DIFFER; fails=$((fails + 1)); }
    bw=$(cut -d' ' -f1 "$WORK/$d.base.txt" | median); nw=$(cut -d' ' -f1 "$WORK/$d.new.txt" | median)
    bm=$(cut -d' ' -f2 "$WORK/$d.base.txt" | median); nm=$(cut -d' ' -f2 "$WORK/$d.new.txt" | median)
    lam=$(echo $la | tr ' ' '\n' | median)
    printf '%-22s %10.2f %10.2f %10.0f %10.0f %8s %s\n' "$d" "$(echo "$bw/1000" | bc -l)" "$(echo "$nw/1000" | bc -l)" \
        "$(echo "$bm/1024" | bc -l)" "$(echo "$nm/1024" | bc -l)" "$lam" "$same"
done
echo "logs: $WORK"
exit $fails
