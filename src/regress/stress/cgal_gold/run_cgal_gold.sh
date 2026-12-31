#!/usr/bin/env bash
# CGAL exact golden over the any-angle gold clips (regress/anyangle/gold/{clips,synth}/*.json).
#   run_cgal_gold.sh [--xcheck N]
# For every clip and op (OR AND NOT XOR BNOTA): our result C must satisfy the exact tube check
# C in E(+)S_1/2 and E(-)S_1/2 in C (one snap rounding).  --xcheck N also compares CGAL's exact
# areas with the independent Fraction gold (gold_check.py) on the first N clips.
# Exit 77: skipped, no CGAL or no clips.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
GOLD=$HERE/../../anyangle/gold
EXE=$HERE/cgal_bool_gold
CGAL=${CGAL_ROOT:-/scratch1/skoranne/CURVILINEAR_KERNELS/src/CGAL-5.6}
if [ ! -x "$EXE" ] && ! ls -d "$CGAL"/*/include >/dev/null 2>&1; then echo "[SKIP] cgal gold: no CGAL in $CGAL (CGAL_ROOT)"; exit 77; fi
if [ ! -x "$EXE" ] || [ "$HERE/cgal_bool_gold.cpp" -nt "$EXE" ]; then
  INC=$(ls -d "$CGAL"/*/include | sed 's/^/-I/' | tr '\n' ' ')
  # header-only build without GMP first; fall back to GMP/MPFR (older CGAL / gcc 8: ambiguous
  # Quotient<MP_Float> in Lazy.h). -pthread: CGAL's lazy kernel aborts without it on some hosts.
  g++ -O2 -std=c++17 -pthread -DCGAL_DISABLE_GMP $INC "$HERE/cgal_bool_gold.cpp" -o "$EXE" 2>/dev/null ||
    g++ -O2 -std=c++17 -pthread $INC "$HERE/cgal_bool_gold.cpp" -o "$EXE" -lgmpxx -lgmp -lmpfr || exit 2
fi
XN=0; [ "${1:-}" = --xcheck ] && XN=${2:-10}
n=0; fail=0; klfail=0; xbad=0; terr=0
shopt -s nullglob
set -- "$GOLD"/clips/*.json "$GOLD"/synth/*.json
[ $# -gt 0 ] || { echo "[SKIP] cgal gold: no clip JSON yet (run regress/anyangle/gold/run_gold.sh first)"; exit 77; }
for j in "$@"; do
  n=$((n+1))
  out=$("$EXE" "$j" --assert 2>&1); rc=$?
  # rc 1 = tube failure; rc 3 = CGAL threw even after the fan-triangle retry (tool error, not ours)
  if [ $rc = 3 ]; then terr=$((terr+1)); echo "TOOL-ERROR $j"; echo "$out" | grep -E 'ERROR|exception'
  elif [ $rc != 0 ]; then fail=$((fail+1)); echo "FAIL $j"; echo "$out" | grep -E 'FAIL|ERROR'; fi
  "$EXE" "$j" --cand kl --assert >/dev/null 2>&1 || klfail=$((klfail+1))
  if [ $n -le $XN ]; then
    a=$(echo "$out" | sed -n 's/^\([A-Z]*\) *area(E)=\([0-9.]*\).*/\1 \2/p')
    b=$(python3 "$GOLD/gold_check.py" "$j" 2>/dev/null | sed -n 's/^GOLD op=\([A-Z]*\) *exact_area=\([0-9.]*\).*/\1 \2/p' |
        awk '{printf "%s %.6f\n", $1, $2}')
    [ "$a" = "$b" ] || { xbad=$((xbad+1)); echo "XCHECK MISMATCH $j"; echo "$a"; echo "$b"; }
  fi
done
echo "== CGAL golden: $n clips, $fail tube failure(s) (ours), KLayout fails on $klfail; CGAL tool errors $terr; xcheck mismatches $xbad/$XN =="
[ $fail = 0 ] && [ $xbad = 0 ]
