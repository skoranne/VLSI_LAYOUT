#!/usr/bin/env bash
# OASIS MULTIGON (curvilinear OASIS): reader, writer, CTR and viewer (README.md)
#   1. test_multigon.py: random and forbidden records against mg_ref.py; kl_multigon.py: the flattened files
#   2. gen_rose.py -> db_dxf2oas --multigon: the Persian rose as periodic B-splines, and as polylines
#   3. check_rose.py: the control points in the file are the rounded ones of the drawing, sizes, MPW_MERGE
#   4. CTR on the MULTIGON file: MRC and OPC checks; kl_rose.py: the same in KLayout from scipy's outlines
#   5. a Persian design with rational curves (../curvi) as Beziers against its polylines
#   6. MAGVIEWER, when there is a display: view_rose.py compares the picture with one drawn from scipy's outlines
#   run_multigon.sh [--out DIR]
# Env: MAGPARSER_EXE, MAGVIEWER_EXE, DXF2OAS_EXE, MULTIGON_EXE, KLAYOUT; OPC_STUDIO=DIR/src and OPC_PYTHON (with
# loguru, construct, scipy) add opc-studio, another reader and writer of the format.  Exit status = failed checks.
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
MP="${MAGPARSER_EXE:-$SRC/MAGPARSER.exe}"
MV="${MAGVIEWER_EXE:-$SRC/MAGVIEWER.exe}"
D2O="${DXF2OAS_EXE:-$SRC/db/db_dxf2oas}"
MG="${MULTIGON_EXE:-$SRC/db/db_multigon}"
KL="${KLAYOUT:-klayout}"
OUT=""
while [ $# -gt 0 ]; do
  case "$1" in --out) OUT="$2"; shift ;; esac
  shift
done
for x in "$MP" "$D2O" "$MG"; do [ -x "$x" ] || { echo "[FAIL] multigon: $x not built"; exit 1; }; done
command -v "$KL" > /dev/null || { echo "[SKIP] multigon: klayout not found"; exit 0; }
python3 -c 'import scipy, contourpy' 2> /dev/null || { echo "[SKIP] multigon: needs scipy and contourpy"; exit 0; }
if [ -z "$OUT" ]; then OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT; else mkdir -p "$OUT"; fi
OUT="$(cd "$OUT" && pwd)"
export PYTHONDONTWRITEBYTECODE=1 OMP_STACKSIZE="${OMP_STACKSIZE:-1G}"
ulimit -s unlimited 2> /dev/null

records() {
  mkdir -p "$OUT/records"
  if [ -n "${OPC_STUDIO:-}" ]; then "${OPC_PYTHON:-python3}" "$HERE/test_multigon.py" "$OUT/records" --tool "$MG" --opc "$OPC_STUDIO" 2>&1 | grep -v WARNING
  else python3 "$HERE/test_multigon.py" "$OUT/records" --tool "$MG"; fi
  "$KL" -b -r "$HERE/kl_multigon.py" -rd dir="$OUT/records" 2>&1
}

rational() {
  mkdir -p "$OUT/rational"; cd "$OUT/rational" || return
  python3 "$HERE/../curvi/gen_persian.py" . --fold 6 --rot 7.3 > gen.log 2>&1 || { echo "[FAIL] gen_persian"; return; }
  local b; b="$(basename "$(ls persian_*.dxf)" .dxf)"
  "$D2O" "$b.dxf" curves.oas --layermap "$b.layermap" --multigon > curves.log && "$MG" curves.oas flat.oas --flatten \
    && "$D2O" "$b.dxf" poly.oas --layermap "$b.layermap" --keyhole > poly.log || { echo "[FAIL] $b: db_dxf2oas or db_multigon"; return; }
  "$KL" -b -r "$HERE/kl_rose.py" -rd mode=rational -rd dir=. -rd name="$b" 2>&1
}

rose() {
  cd "$OUT" || return
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 "$HERE/gen_rose.py" "$OUT/rose" || { echo "[FAIL] gen_rose.py"; return; }
  "$D2O" rose.dxf rose.oas --hier --unit 4 --layermap rose.layermap --multigon > d2o.log || { echo "[FAIL] db_dxf2oas --multigon"; return; }
  "$D2O" rose.dxf rose_poly.oas --hier --unit 4 --tol 0.5 --layermap rose.layermap > d2o_poly.log || { echo "[FAIL] db_dxf2oas"; return; }
  "$MG" rose.oas rose_flat.oas --flatten > flat.log || { echo "[FAIL] db_multigon --flatten"; return; }
  "$SRC/db/MPW_MERGE" -o merged.oas rose.oas rational/curves.oas --verify > merge.log 2>&1 || { echo "[FAIL] MPW_MERGE"; tail -3 merge.log; }
  "$SRC/db/db_oascheck" rose.oas > oascheck.log || { echo "[FAIL] db_oascheck"; tail -3 oascheck.log; }
  python3 "$HERE/check_rose.py" "$OUT" || echo "[FAIL] check_rose.py"
  local k n="${OMP_NUM_THREADS:-8}" pid=()
  for k in rose rose_poly; do
    mkdir -p "tmp_$k"
    { echo "program $k"; echo "var temp_folder $OUT/tmp_$k/"; echo "var temporary_layers 2"; echo "var anyangle 1"
      echo "decl design d = $OUT/$k.oas"; echo "decl memory m = nothing"; echo "exec init m:nothing"
      cat << EOF
exec run m:w     = d:1:0 UNDEROVER m:nothing 0.044
exec run m:wr    = d:1:0 @ m:w
exec run m:width = m:wr SHRINK m:nothing 0.014
exec run m:s     = d:1:0 OVERUNDER m:nothing 0.044
exec run m:sr    = m:s @ d:1:0
exec run m:space = m:sr SHRINK m:nothing 0.014
exec run m:area  = d:1:0 AREA nothing < 0.0121
exec run m:box   = d:1:0 EXTENT nothing
exec run m:clear = m:box @ d:1:0
exec run m:hole  = m:clear AREA nothing < 0.0121
exec run m:lost  = d:2:0 NOT_INTERACT d:1:0
exec run m:epe   = d:2:0 @ d:1:0
EOF
      for l in width space area hole lost epe w; do echo "exec oasout m:$l $OUT/${k}_$l.oas 1 0"; done
      echo "end"; } > "$k.ctr"
    ( cd "$SRC" && OMP_NUM_THREADS=$(( n > 1 ? n / 2 : 1 )) KMP_BLOCKTIME=0 "$MP" "$OUT/$k.ctr" 64 ) > "$k.log" 2>&1 & pid+=($!)
  done
  for k in rose rose_poly; do
    wait "${pid[0]}"; rc=$?; pid=("${pid[@]:1}")
    if [ $rc -ne 0 ] || grep -q "^ *ERROR" "$k.log"; then echo "[FAIL] MAGPARSER $k.ctr"; grep "ERROR\|forrtl" "$k.log" | head -5; fi
  done
  "$KL" -b -r "$HERE/kl_rose.py" -rd mode=rose -rd dir="$OUT" 2>&1
  if [ -z "${DISPLAY:-}" ] || [ ! -x "$MV" ]; then echo "[SKIP] viewer: no display or no MAGVIEWER.exe"; return; fi
  local pic
  for pic in "rose_TOP --flatten" "rose_ROSE --flatten --cell ROSE"; do
    set -- $pic
    ( cd "$SRC" && MAGVIEWER_SIZE=1400x1000 MAGVIEWER_SCREENSHOT="$OUT/$1.ppm" timeout 100 "$MV" "$OUT/rose.oas" "${@:2}" ) > "$1.log" 2>&1
    if [ -s "$1.ppm" ]; then python3 "$HERE/view_rose.py" "$OUT" "${1#rose_}" || echo "[FAIL] view_rose.py $1"
    else echo "[SKIP] viewer: no picture ($(tail -1 "$1.log"))"; fi
  done
}
rational > "$OUT/rational.txt" 2>&1 & a=$!
records > "$OUT/records.txt" 2>&1 & b=$!
wait $a                                  # MPW_MERGE needs its file
rose > "$OUT/rose.txt" 2>&1
wait $b
cat "$OUT/records.txt" "$OUT/rational.txt" "$OUT/rose.txt" | tee "$OUT/all.txt"
fails=$(grep -c "^\[FAIL\]" "$OUT/all.txt")
n=$(grep -c "^\[PASS\]" "$OUT/all.txt")
[ "$n" -ge 19 ] || { echo "[FAIL] only $n checks were made"; fails=$((fails + 1)); }
echo "== multigon total: $fails failure(s), $n passed =="
exit "$fails"
