#!/bin/bash
# P3 perf regression: transient peak memory (bytes/box) of compact-layer encode, pack, part merge
# and snap spill, plus bit-identity of their results, on a fixed synthetic 8M-box layer.
#   bash regress/perf/p3/run.sh [libdir]      (from src/; libdir holds libmagparser.a, default .)
# Builds compact_peak.exe against libdir/libmagparser.a + db/liblayoutdb.a (nvfortran on PATH,
# module files in src/), runs it on the host path (OMP_TARGET_OFFLOAD=DISABLED, 8 threads) and
# fails if a peak exceeds its threshold or a digest differs from the pre-P3 engine's.
# Peak memory is VmHWM after a /proc/self/clear_refs reset (Linux). Exit status = failures.
set -u
here=$(cd "$(dirname "$0")" && pwd)
src=$(cd "$here/../../.." && pwd)
lib=$(cd "${1:-$src}" && pwd)
work=$(mktemp -d /tmp/p3perf.XXXXXX)
trap 'rm -rf "$work"' EXIT
F="-cuda -O3 -fno-strict-aliasing -Mpreprocess -mp=gpu -gpu=ccnative -DMAGPARSER_OFFLOAD -fopenmp"
NVCOMP=/home/skoranne/OSS_DOWNLOADS/nvcomp-linux-sbsa-5.2.0.10_cuda13-archive/lib
L="-lz -lstdc++ -lsnappy -lzstd -lpthread"
[ -d "$NVCOMP" ] && L="$L -L$NVCOMP -Wl,-rpath,$NVCOMP -lnvcomp"
FC=${FORTRAN_COMPILER:-nvfortran}
( cd "$src" && $FC $F -c "$here/compact_peak.f90" -o "$work/compact_peak.o" ) 2>&1 | grep -iE "error|severe" && exit 1
$FC $F "$work/compact_peak.o" "$lib/libmagparser.a" -o "$work/compact_peak.exe" "$src/db/liblayoutdb.a" $L 2>&1 \
  | grep -iE "error|undefined" && exit 1

N=8000000
fails=0
# name | args | env | metric (PEAK phase field) | limit B/box | expected digest (pre-P3 engine)
# Baseline (pre-P3) values at N=8M, 8 threads: encode 32 total, pack 26.3 total, merge 16.7
# transient, save 48 transient, wide encode 60 total. After P3: 24, 26.4, 8.6, 20.6, 29.4.
check() {
  local name=$1 args=$2 envs=$3 phase=$4 field=$5 limit=$6 digest=$7 out val got
  out=$(cd "$work" && env OMP_TARGET_OFFLOAD=DISABLED OMP_NUM_THREADS=8 $envs ./compact_peak.exe $args 2>&1)
  val=$(echo "$out" | awk -v p="$phase" -v f="$field" '$1=="PEAK" && $2==p { for (i=3;i<NF;i++) if ($i==f"=") print $(i+1) }')
  got=$(echo "$out" | awk '$1=="DIGEST"{print $2}')
  if [ -z "$val" ]; then echo "FAIL $name: no PEAK $phase line"; echo "$out" | tail -3; fails=$((fails+1)); return; fi
  if awk -v v="$val" -v l="$limit" 'BEGIN{exit !(v > l)}'; then
     echo "FAIL $name: $field = $val B/box > $limit"; fails=$((fails+1))
  else
     echo "ok   $name: $field = $val B/box (limit $limit)"
  fi
  if [ "$got" != "$digest" ]; then echo "FAIL $name: digest $got != $digest"; fails=$((fails+1)); fi
}
check encode      "encode $N 64"     ""                              encode total_B_per_box      27 74CA4221B83EAD93
check pack        "encode $N 64"     ""                              pack   total_B_per_box      29 74CA4221B83EAD93
check merge       "merge $N 64 8"    ""                              merge  transient_B_per_box  11 74CA4221B83EAD93
check save        "save $N 64"       ""                              save   transient_B_per_box  24 881C05947205E316
check wide_encode "encode $N 64"     "MAGPARSER_COMPACT_FORCE_WIDE=1" encode total_B_per_box      33 0F41441FE21186B6
check wide_merge  "merge $N 64 8"    "MAGPARSER_COMPACT_FORCE_WIDE=1" merge  transient_B_per_box  17 0F41441FE21186B6
check many_shapes "encode $N 65536"  ""                              encode total_B_per_box      27 5CE61CE98FFD0AD5
echo "p3 perf regression: $fails failure(s)"
exit $fails
