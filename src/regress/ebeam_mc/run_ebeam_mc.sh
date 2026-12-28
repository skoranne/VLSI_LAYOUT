#!/usr/bin/env bash
# Ebeam mask-writer Monte Carlo regression (CPU quick by default; GPU optional).
# Usage: run_ebeam_mc.sh [--out DIR] [--gpu] [--nprimary N] [--layer LI1|POLY|BOTH]
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
OUT="${OUT:-/tmp/ebeam_mc_regress}"
GPU=0
NPRIMARY=20000
PIXEL=40
LAYER=BOTH
while [ $# -gt 0 ]; do
  case "$1" in
    --out) OUT="$2"; shift ;;
    --gpu) GPU=1 ;;
    --nprimary) NPRIMARY="$2"; shift ;;
    --pixel-nm) PIXEL="$2"; shift ;;
    --layer) LAYER="$2"; shift ;;
  esac
  shift
done
mkdir -p "$OUT"
fails=0
run_one() {
  local layer="$1"
  local od="$OUT/$layer"
  mkdir -p "$od"
  local cmd=("$JULIA" --startup-file=no "$HERE/ebeam_mc.jl" --synthetic-sky130 --layer "$layer" --out "$od" --nprimary "$NPRIMARY" --pixel-nm "$PIXEL")
  if [ "$GPU" -eq 1 ]; then cmd+=(--gpu); fi
  echo "== ebeam_mc $layer =="
  "${cmd[@]}" > "$od/run.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then
    echo "[FAIL] $layer rc=$rc"; tail -20 "$od/run.log" | sed 's/^/  /'; fails=$((fails+1)); return
  fi
  if grep -q "pass=true" "$od/report.txt"; then
    echo "[PASS] $layer $(grep -E 'contrast=|proximity_fp=|missing=|phonon_share=|photon_share=' "$od/report.txt" | tr '\n' ' ')"
  else
    echo "[FAIL] $layer report failed"; tail -20 "$od/report.txt" | sed 's/^/  /'; fails=$((fails+1))
  fi
}
case "$LAYER" in
  BOTH) run_one LI1; run_one POLY ;;
  LI1|POLY) run_one "$LAYER" ;;
  *) echo "unknown layer $LAYER"; exit 2 ;;
esac

if [ "$GPU" -eq 1 ]; then
  echo "== event counters =="
  "$JULIA" --startup-file=no "$HERE/test_counters_gpu.jl" > "$OUT/counters.log" 2>&1 || fails=$((fails+1))
  tail -1 "$OUT/counters.log"
fi

# GEANT4/G4CMP reference calibration (photon refs; phonon ref marked unavailable in bridge)
echo "== GEANT4/G4CMP calibration =="
"$JULIA" --startup-file=no "$HERE/calibrate_geant4.jl" --out "$OUT/calibration" > "$OUT/calibration.log" 2>&1
rc=$?
if [ $rc -eq 0 ] && grep -q "CALIBRATION PASS" "$OUT/calibration.log"; then
  echo "[PASS] calibration $(grep CALIBRATION "$OUT/calibration.log" | tail -1)"
else
  echo "[FAIL] calibration"; tail -10 "$OUT/calibration.log" | sed 's/^/  /'; fails=$((fails+1))
fi
echo "== ebeam_mc: $fails failure(s) =="
exit "$fails"
