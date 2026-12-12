#!/usr/bin/env bash
# SKY130 ebeam mask writer flow regression.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
OUT="${OUT:-/tmp/sky130_ebeam_flow}"
NPRIMARY="${NPRIMARY:-20000}"
PIXEL="${PIXEL:-40}"
BIAS="${BIAS:-0}"
mkdir -p "$OUT"
fails=0
for layer in LI1 POLY; do
  echo "== SKY130 ebeam mask writer flow $layer =="
  "$JULIA" --startup-file=no "$HERE/sky130_ebeam_flow.jl" --layer "$layer" --out "$OUT/$layer" --nprimary "$NPRIMARY" --pixel-nm "$PIXEL" --bias-nm "$BIAS" > "$OUT/$layer.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then
    echo "[FAIL] $layer rc=$rc"; tail -10 "$OUT/$layer.log" | sed 's/^/  /'; fails=$((fails+1)); continue
  fi
  if grep -q "pass=true" "$OUT/$layer/flow_report_$layer.txt"; then
    echo "[PASS] $layer $(grep -E 'contrast=|proximity_fp=|missing=|phonon_share=|photon_share=' "$OUT/$layer/flow_report_$layer.txt" | tr '\n' ' ')"
  else
    echo "[FAIL] $layer"; fails=$((fails+1))
  fi
  echo "  shots: $OUT/$layer/shots_$layer.csv"
  echo "  report: $OUT/$layer/flow_report_$layer.txt"
done
echo "== SKY130 ebeam flow: $fails failure(s) =="
exit "$fails"
