#!/usr/bin/env bash
# CGAL exact golden over the any-angle gold clips (regress/anyangle/gold/{clips,synth}/*.json).
#   run_cgal_gold.sh [--xcheck N]
# For every clip and op (OR AND NOT XOR BNOTA): our result C must satisfy the exact tube check
# C in E(+)S_1/2 and E(-)S_1/2 in C (one snap rounding).  --xcheck N also compares CGAL's exact
# areas with the independent Fraction gold (gold_check.py) on the first N clips.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
GOLD=$HERE/../../anyangle/gold
EXE=$HERE/cgal_bool_gold
CGAL=${CGAL_ROOT:-/scratch1/skoranne/CURVILINEAR_KERNELS/src/CGAL-5.6}
if [ ! -x "$EXE" ] || [ "$HERE/cgal_bool_gold.cpp" -nt "$EXE" ]; then
  INC=$(ls -d "$CGAL"/*/include | sed 's/^/-I/' | tr '\n' ' ')
  g++ -O2 -std=c++17 -DCGAL_DISABLE_GMP $INC "$HERE/cgal_bool_gold.cpp" -o "$EXE" || exit 2
fi
XN=0; [ "${1:-}" = --xcheck ] && XN=${2:-10}
n=0; fail=0; klfail=0; xbad=0
for j in "$GOLD"/clips/*.json "$GOLD"/synth/*.json; do
  n=$((n+1))
  out=$("$EXE" "$j" --assert 2>&1) || { fail=$((fail+1)); echo "FAIL $j"; echo "$out" | grep -E 'FAIL|ERROR'; }
  "$EXE" "$j" --cand kl --assert >/dev/null 2>&1 || klfail=$((klfail+1))
  if [ $n -le $XN ]; then
    a=$(echo "$out" | sed -n 's/^\([A-Z]*\) *area(E)=\([0-9.]*\).*/\1 \2/p')
    b=$(python3 "$GOLD/gold_check.py" "$j" 2>/dev/null | sed -n 's/^GOLD op=\([A-Z]*\) *exact_area=\([0-9.]*\).*/\1 \2/p' |
        awk '{printf "%s %.6f\n", $1, $2}')
    [ "$a" = "$b" ] || { xbad=$((xbad+1)); echo "XCHECK MISMATCH $j"; echo "$a"; echo "$b"; }
  fi
done
echo "== CGAL golden: $n clips, $fail tube failure(s) (ours), KLayout fails on $klfail; xcheck mismatches $xbad/$XN =="
[ $fail = 0 ] && [ $xbad = 0 ]
