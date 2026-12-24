#!/usr/bin/env bash
# A wafer level mask after curvilinear ILT in Persian ornament (README.md):
#   1. gen_wafer_ilt.py: ILT of the tiles, the chip as DXF with C2 cubic SPLINEs and INSERT arrays
#   2. db_dxf2oas --hier --unit 4: polylines within 0.5 dbu, at mask scale (4x), hierarchy kept
#   3. MAGPARSER: MRC (width, space, shape and hole area), OPC (targets without a mask shape, assists)
#      and MDP (figure counts) on the whole chip through `decl isodesign`
#   4. KLayout: chip counts, opening and closing in windows, every planted violation and nothing else
#   5. test_iso.py: `decl isodesign` equals `decl design` on random crowded placements
#   run_wafer_ilt.sh [--chip-mm 10] [--jobs 8] [--out DIR]
# Env: MAGPARSER_EXE, DXF2OAS_EXE, KLAYOUT. Exit status = number of failed checks.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
MP="${MAGPARSER_EXE:-$SRC/MAGPARSER.exe}"
D2O="${DXF2OAS_EXE:-$SRC/db/db_dxf2oas}"
KL="${KLAYOUT:-klayout}"
CHIP=10; JOBS=8; OUT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --chip-mm) CHIP="$2"; shift ;;
    --jobs) JOBS="$2"; shift ;;
    --out) OUT="$2"; shift ;;
  esac
  shift
done
for x in "$MP" "$D2O"; do [ -x "$x" ] || { echo "[FAIL] wafer_ilt: $x not built"; exit 1; }; done
command -v "$KL" > /dev/null || { echo "[SKIP] wafer_ilt: klayout not found"; exit 0; }
python3 -c 'import scipy, contourpy' 2> /dev/null || { echo "[SKIP] wafer_ilt: needs scipy and contourpy"; exit 0; }
if [ -z "$OUT" ]; then OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT; else mkdir -p "$OUT"; fi
OUT="$(cd "$OUT" && pwd)"
export OMP_STACKSIZE="${OMP_STACKSIZE:-1G}"
ulimit -s unlimited 2> /dev/null
fails=0
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 "$HERE/gen_wafer_ilt.py" "$OUT/chip" --chip-mm "$CHIP" --jobs "$JOBS" || { echo "[FAIL] gen_wafer_ilt"; exit 1; }
"$D2O" "$OUT/chip.dxf" "$OUT/chip.oas" --hier --unit 4 --tol 0.5 --layermap "$OUT/chip.layermap" > "$OUT/dxf2oas.log" 2>&1 \
  || { echo "[FAIL] db_dxf2oas --hier"; tail -3 "$OUT/dxf2oas.log"; exit 1; }

ctr() {                                              # ctr NAME DECL: header, the rules from stdin, end
  mkdir -p "$OUT/tmp_$1"
  { echo "program $1"; echo "var temp_folder $OUT/tmp_$1/"; echo "var temporary_layers 2"; echo "var anyangle 1"
    echo "decl $2"; echo "decl memory m = nothing"; echo "exec init m:nothing"; cat; echo "end"; } > "$OUT/$1.ctr"
}
ISO="isodesign d = $OUT/chip.oas REACH 0.18"
# mask um. 0.044: half of the smallest width and space; 0.014: residues of the rounding at corners are thinner
ctr mrc "$ISO" << EOF
exec run m:w     = d:1:0 UNDEROVER m:nothing 0.044
exec run m:wr    = d:1:0 @ m:w
exec run m:width = m:wr SHRINK m:nothing 0.014
exec run m:area  = d:1:0 AREA nothing < 0.0121
exec run m:main  = d:1:0 INTERACT d:2:0
exec run m:sraf  = d:1:0 NOT_INTERACT d:2:0
exec run m:lost  = d:2:0 NOT_INTERACT d:1:0
exec isoout d:1:0 d
exec isoout d:2:0 d
exec isoout m:main d
exec isoout m:sraf d
exec isoout m:w d $OUT/m_open.oas 1 0
exec isoout m:width d $OUT/m_width.oas 1 0
exec isoout m:area d $OUT/m_area.oas 1 0
exec isoout m:lost d $OUT/m_lost.oas 1 0
exec measure d:1:0
EOF
ctr clear "$ISO" << EOF
exec run m:s     = d:1:0 OVERUNDER m:nothing 0.044
exec run m:sr    = m:s @ d:1:0
exec run m:space = m:sr SHRINK m:nothing 0.014
exec run m:box   = d:1:0 EXTENT nothing
exec run m:clear = m:box @ d:1:0
exec run m:hole  = m:clear AREA nothing < 0.0121
exec isoout m:s d $OUT/m_close.oas 1 0
exec isoout m:space d $OUT/m_space.oas 1 0
exec isoout m:hole d $OUT/m_hole.oas 1 0
EOF
"$KL" -b -r "$HERE/test_iso.py" -rd mode=make -rd dir="$OUT" || { echo "[FAIL] test_iso.py make"; fails=$((fails + 1)); }
for k in iso flat; do
  { echo "exec run m:or    = d:1:0 + d:2:0"
    echo "exec run m:open  = d:1:0 UNDEROVER m:nothing 0.05"
    echo "exec run m:close = d:1:0 OVERUNDER m:nothing 0.1"
    echo "exec run m:g     = d:2:0 SIZE m:nothing 0.08"
    echo "exec run m:far   = m:g @ d:1:0"
    echo "exec run m:not   = d:1:0 @ d:2:0"
    for o in or open close far not; do
      if [ $k = iso ]; then echo "exec isoout m:$o d $OUT/iso_$o.oas 1 0"; else echo "exec oasout m:$o $OUT/flat_$o.oas 1 0"; fi
    done; } | { if [ $k = iso ]; then ctr iso "isodesign d = $OUT/iso.oas REACH 0.4"; else ctr flat "design d = $OUT/iso.oas"; fi; }
done
# the four runs share the threads
n="${OMP_NUM_THREADS:-$(nproc)}"; n=$(( n / 3 > 0 ? n / 3 : 1 ))
runs=(mrc clear iso flat); pid=()
for r in "${runs[@]}"; do ( cd "$SRC" && OMP_NUM_THREADS=$n KMP_BLOCKTIME=0 "$MP" "$OUT/$r.ctr" 64 ) > "$OUT/$r.log" 2>&1 & pid+=($!); done
for i in "${!runs[@]}"; do
  wait "${pid[$i]}"; rc=$?
  if [ $rc -ne 0 ] || grep -q "^ *ERROR" "$OUT/${runs[$i]}.log"; then
    echo "[FAIL] MAGPARSER ${runs[$i]}.ctr rc=$rc"; grep "ERROR\|forrtl" "$OUT/${runs[$i]}.log" | head -5; fails=$((fails + 1))
  fi
done
grep -h "INFO: isodesign d: $OUT/chip\|^ISOOUT\|^MEASURE" "$OUT/mrc.log" "$OUT/clear.log" | awk '!seen[$0]++' | sed "s#$OUT/##"
"$KL" -b -r "$HERE/kl_wafer_ilt.py" -rd dir="$OUT" > "$OUT/kl.log" 2>&1 &
"$KL" -b -r "$HERE/test_iso.py" -rd mode=check -rd dir="$OUT" > "$OUT/kl_iso.log" 2>&1
wait $!
cat "$OUT/kl.log" "$OUT/kl_iso.log"
grep -q "^== wafer_ilt" "$OUT/kl.log" || { echo "[FAIL] kl_wafer_ilt.py"; fails=$((fails + 1)); }
[ "$(grep -c "isodesign .*polygons, difference" "$OUT/kl_iso.log")" = 5 ] || { echo "[FAIL] test_iso.py check"; fails=$((fails + 1)); }
fails=$((fails + $(cat "$OUT/kl.log" "$OUT/kl_iso.log" | grep -c "^\[FAIL\]")))
echo "== wafer_ilt total: $fails failure(s) =="
exit "$fails"
