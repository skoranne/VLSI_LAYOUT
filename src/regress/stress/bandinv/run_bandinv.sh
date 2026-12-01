#!/usr/bin/env bash
# Band invariance of the any-angle Booleans (plan D3): for each (design, seam G, band rows m)
# the banded result (bands of m*G rows rounded independently, joined across seams) must equal
# the one-pass seam result trapezoid for trapezoid (MAGPARSER_TRAP_BAND_CHECK -> BANDCHECK).
#   run_bandinv.sh [MAGPARSER.exe] [workdir]
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=$(readlink -f "${1:-$HERE/../../../MAGPARSER.exe}"); W=${2:-${TMPDIR:-/tmp}/bandinv}; mkdir -p "$W"
D=${STRESS_DESIGNS:-/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS}
fail=0; tot=0
for cfg in "ROTATION/SDT16S_R015.oas 65536 1" "ROTATION/SDT16S_R015.oas 4096 7" \
           "ROTATION/SDT16S_R030.oas 1024 50" "ROTATION/SDT16S_R045.oas 65536 3"; do
  set -- $cfg
  tag=$(basename $1 .oas)_G$2_m$3
  sed -e "s#@WORK@#$W#" -e "s#@DESIGN@#$D/$1#" -e "s#@A@#L65_D20#" -e "s#@B@#L66_D20#" "$HERE/bandinv.ctr.in" > "$W/$tag.ctr"
  MAGPARSER_TRAP_SEAM_GRID=$2 MAGPARSER_TRAP_BAND_ROWS=$3 MAGPARSER_TRAP_BAND_CHECK=1 "$EXE" "$W/$tag.ctr" 64 > "$W/$tag.log" 2>&1
  p=$(grep -a -c 'CK PASS' "$W/$tag.log"); f=$(grep -a -c 'CK FAIL' "$W/$tag.log")
  tot=$((tot+1))
  if [ "$p" = 5 ] && [ "$f" = 0 ]; then echo "PASS $tag (5/5 ops)"; else echo "FAIL $tag pass=$p fail=$f"; fail=$((fail+1)); fi
done
echo "== bandinv: $((tot-fail))/$tot configurations band-invariant =="
[ $fail = 0 ]
