#!/usr/bin/env bash
# Byte-identity of db_multibeam_writer's default (fracture=pixel) mode between two builds.
# Usage: check_legacy_identity.sh OLD_BIN NEW_BIN [WORKDIR]     exit 0 = identical
# Inputs: a two-layer rectangle case written by CircleFrac.write_oasis (always) and, when a
# Python with gdstk is available ($GDSTK_PYTHON), the multibeam regression case (any-angle
# triangle, 3x3 array).  Each input runs four configurations, including the rejected multi-layer
# call; the OASIS shots, the shots CSV, the report and the exit status must all be identical.
set -u
abs() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
OLD=$(abs "$1"); NEW=$(abs "$2"); HERE=$(cd "$(dirname "$0")" && pwd)
[ -x "$OLD" ] && [ -x "$NEW" ] || { echo "need two executables"; exit 2; }
WD=${3:-$(mktemp -d -t mbwlegacy.XXXXXX)}; mkdir -p "$WD"
JULIA=${JULIA:-julia}
PY=${GDSTK_PYTHON:-/Users/skoranne/opt/anaconda3/bin/python3}
cases=()
"$JULIA" --startup-file=no -e "include(\"$HERE/../CircleFrac.jl\"); using .CircleFrac;
  rects = [(0,0,20000,20000), (30000,0,100,20000), (30400,0,100,20000), (45000,10000,100,100), (60000,0,1000,1000), (62000,2000,1000,1000)]
  write_oasis(\"$WD/rects_l10.oas\"; rects = rects, layer = 10)
  CircleFrac.write_oasis(\"$WD/rects_l11.oas\"; rects = [(0,0,10,10)], layer = 11)" || exit 2
cases+=(rects_l10)
if "$PY" -c "import gdstk" 2>/dev/null; then "$PY" "$HERE/mk_mbw_case_gdstk.py" "$WD/gdstk_case.oas" && cases+=(gdstk_case); fi
fail=0
for c in "${cases[@]}"; do
  for side in old new; do
    d="$WD/$c.$side"; mkdir -p "$d"; cp "$WD/$c.oas" "$d/t.oas"; B=$OLD; [ $side = new ] && B=$NEW
    ( cd "$d"
      "$B" t.oas a.oas layer=10/0 pixel_nm=20 passes=8 report=a.report.txt; echo "a rc=$?"
      "$B" t.oas b.oas layer=10/0 pixel_nm=20 passes=1 report=b.report.txt; echo "b rc=$?"
      "$B" t.oas c.oas layer=10/0 pixel_nm=40 mode=raster dac_bits=8 report=c.report.txt; echo "c rc=$?"
      "$B" t.oas d.oas pixel_nm=25 report=d.report.txt; echo "d rc=$?" ) > "$d/rc.txt" 2>&1
  done
  for f in $(cd "$WD/$c.old" && ls a.* b.* c.* d.* rc.txt 2>/dev/null); do
    if cmp -s "$WD/$c.old/$f" "$WD/$c.new/$f"; then echo "identical $c/$f"; else echo "DIFFERENT $c/$f"; fail=1; fi
  done
  [ -f "$WD/$c.new/d.oas" ] || [ ! -f "$WD/$c.old/d.oas" ] || { echo "DIFFERENT $c/d.oas presence"; fail=1; }
done
[ $fail = 0 ] && echo "PASS legacy byte identity ($WD)" || echo "FAIL legacy byte identity ($WD)"
exit $fail
