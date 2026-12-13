#!/usr/bin/env bash
# Meta-lens / LiNbO3 FDTD analysis integrated with MAGPARSER/KLayout layer export.
# Usage: run_metalens_magparser.sh [--design OAS] [--layer 66/20] [--out DIR]
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
KLAYOUT_BIN="${KLAYOUT:-$(command -v klayout || true)}"
OUT="${OUT:-/tmp/metalens_fdtd}"
DESIGN="${DESIGN:-/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/SMALL_SDT/SDT_16.oas}"
LAYER="${LAYER:-66/20}" # POLY default
while [ $# -gt 0 ]; do
  case "$1" in
    --design) DESIGN="$2"; shift ;;
    --layer) LAYER="$2"; shift ;;
    --out) OUT="$2"; shift ;;
  esac
  shift
done
mkdir -p "$OUT"
BOXES="$OUT/boxes_${LAYER//\//_}.tsv"
# Export layer boxes via KLayout (MAGPARSER ecosystem tool) for FDTD mask profile.
if [ -n "$KLAYOUT_BIN" ] && [ -f "$DESIGN" ]; then
  "$KLAYOUT_BIN" -b -r "$HERE/export_boxes.py" -rd in="$DESIGN" -rd layer="$LAYER" -rd out="$BOXES" > "$OUT/export.log" 2>&1 || true
fi
if [ ! -s "$BOXES" ]; then
  echo "# synthetic meta-lens grating (nm)" > "$BOXES"
  awk 'BEGIN{for(x=3000;x<9000;x+=800){print x,0,x+400,1000}}' >> "$BOXES"
  echo "export=fallback_synthetic" > "$OUT/export.status"
else
  echo "export=klayout layer=$LAYER design=$DESIGN" > "$OUT/export.status"
fi
echo "== LiNbO3 compact-FDTD meta-lens analysis =="
MASK_BOXES="$BOXES" LN_FDTD_OUT="$OUT" "$JULIA" --startup-file=no "$HERE/ln_fdtd_compact.jl" > "$OUT/run.log" 2>&1
rc=$?
cat "$OUT/run.log" | tail -20
# self-check
if [ ! -f "$OUT/report.txt" ]; then echo "[FAIL] missing report"; exit 1; fi
grep -q "operator=4th-order-compact-Lele" "$OUT/report.txt" || { echo "[FAIL] missing compact operator marker"; exit 1; }
grep -q "geant4_mean_photon_frac=" "$OUT/report.txt" || { echo "[FAIL] missing geant4 comparison"; exit 1; }
grep -q "comparison_physically_equivalent=false" "$OUT/report.txt" || { echo "[FAIL] missing equivalence note"; exit 1; }
if grep -q "^PASS" "$OUT/run.log" && grep -q "pass=true" "$OUT/report.txt"; then
  echo "[PASS] metalens_fdtd"
  echo "report=$OUT/report.txt"
  exit 0
else
  echo "[FAIL] metalens_fdtd rc=$rc"
  exit 1
fi
