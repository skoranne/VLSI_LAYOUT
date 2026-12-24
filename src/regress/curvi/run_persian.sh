#!/usr/bin/env bash
# Rational Persian curvilinear designs (gen_persian.py) through every engine path:
#   1. generator self-check: independent flattening vs exact rational area (kl_persian_oas.py)
#   2. DXF reader (db_dxf2oas) vs the independent flattening, within tol+1 dbu
#   3. MAGPARSER `decl design d = NAME.dxf`: each layer == db_dxf2oas region exactly;
#      OR/AND/NOT/XOR of overlapping layer pairs vs KLayout within 2 dbu
#   4. MAGPARSER on NAME.oas (var anyangle 1): the same Booleans vs KLayout within 2 dbu
#   5. RICTCMP: TRAP vs RICT canonical trapezoids bit-identical (2 insertion orders)
#   --c2: the same on the designs as C2 cubic NURBS (C2CURVE.exe, corners rounded), written as DXF SPLINEs;
#         gen_c2_persian.py checks continuity and distance with scipy and makes the reference data
#   run_persian.sh [--quick] [--c2] [--fold 6,8] [--rot 0,7.3] [--out DIR] [--gen "extra gen_persian.py args"]
# Env: MAGPARSER_EXE, DXF2OAS_EXE, RICTCMP_EXE, C2CURVE_EXE. Exit status = number of failed checks.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
MP="${MAGPARSER_EXE:-$SRC/MAGPARSER.exe}"
D2O="${DXF2OAS_EXE:-$SRC/db/db_dxf2oas}"
RC="${RICTCMP_EXE:-$SRC/RICTCMP.exe}"
C2="${C2CURVE_EXE:-$SRC/C2CURVE.exe}"
FOLD=5,6,7,8,10,12,16; ROT=0,7.3; OUT=""; GEN=""; CURVES=""
while [ $# -gt 0 ]; do
  case "$1" in
    --quick) FOLD=6,7; ROT=0,7.3 ;;
    --c2) CURVES=1 ;;
    --fold) FOLD="$2"; shift ;;
    --rot) ROT="$2"; shift ;;
    --out) OUT="$2"; shift ;;
    --gen) GEN="$2"; shift ;;
  esac
  shift
done
for x in "$MP" "$D2O" "$RC"; do [ -x "$x" ] || { echo "[FAIL] persian: $x not built"; exit 1; }; done
command -v klayout > /dev/null || { echo "[SKIP] persian: klayout not found"; exit 0; }
if [ -z "$OUT" ]; then OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT; else mkdir -p "$OUT"; fi
PAIRS="1:2 1:8 2:8 3:4 4:5 2:5 6:7 6:8 3:7 2:4 5:8 2:9 9:3 9:8"
python3 "$HERE/gen_persian.py" "$OUT" --fold "$FOLD" --rot "$ROT" $GEN || { echo "[FAIL] gen_persian"; exit 1; }
fails=0
designs=("$OUT"/persian_*.dxf)
if [ -n "$CURVES" ]; then
  [ -x "$C2" ] || { echo "[FAIL] persian: $C2 not built"; exit 1; }
  n=0
  for dxf in "${designs[@]}"; do
    base="${dxf%.dxf}"; case "$base" in *_c2) continue ;; esac
    if r="$(python3 "$HERE/gen_c2_persian.py" "$base" "$C2" "$D2O" 2>&1)"; then
      echo "[PASS] $(basename "$base") as C2 curves:$(echo "$r" | sed -n '1s/^C2//p')"; c2[n]="${base}_c2.dxf"; n=$((n + 1))
    else echo "[FAIL] $(basename "$base") as C2 curves"; echo "$r" | tail -5; fails=$((fails + 1)); fi
  done
  designs=("${c2[@]}")
fi
for dxf in "${designs[@]}"; do
  base="${dxf%.dxf}"; name="$(basename "$base")"
  r="$(klayout -b -r "$HERE/kl_persian_oas.py" -rd base="$base" 2>&1)"
  echo "$r" | grep -q "KLPERSIAN RESULT PASS" || { echo "[FAIL] $name generator"; echo "$r" | grep BAD; fails=$((fails + 1)); continue; }
  "$D2O" "$dxf" "$base.dxf.oas" --layermap "$base.layermap" > "$base.dxf.map" 2>&1 || { echo "[FAIL] $name db_dxf2oas"; fails=$((fails + 1)); continue; }
  res="$OUT/$name.res"; mkdir -p "$res/tmp"
  ctr="$res/run.ctr"
  {
    echo "program persian"
    echo "var temp_folder $res/tmp/"
    echo "var temporary_layers 2"
    echo "var anyangle 1"
    echo "decl design x = $dxf"
    echo "decl design o = $base.oas"
    echo "decl memory m = nothing"
    echo "exec init m:nothing"
    for l in 1 2 3 4 5 6 7 8 9; do echo "exec oasout x:L${l}_D0 $res/dxf_L$l.oas 100 0"; done
    for p in $PAIRS; do
      a="${p%%:*}"; b="${p##*:}"
      for s in x o; do
        S=dxf; [ $s = o ] && S=oas
        echo "exec run m:${S}_${a}_${b}_or = $s:L${a}_D0 + $s:L${b}_D0"
        echo "exec run m:${S}_${a}_${b}_and = $s:L${a}_D0 * $s:L${b}_D0"
        echo "exec run m:${S}_${a}_${b}_not = $s:L${a}_D0 @ $s:L${b}_D0"
        echo "exec run m:${S}_${a}_${b}_xor = $s:L${a}_D0 ^ $s:L${b}_D0"
        for op in or and not xor; do echo "exec oasout m:${S}_${a}_${b}_$op $res/${S}_${a}_${b}_$op.oas 100 0"; done
      done
    done
    echo "end"
  } > "$ctr"
  ( cd "$SRC" && MAGPARSER_DXF_LAYERMAP="$base.layermap" "$MP" "$ctr" 64 ) > "$res/run.log" 2>&1 \
    || { echo "[FAIL] $name magparser (see $res/run.log)"; fails=$((fails + 1)); continue; }
  r="$(klayout -b -r "$HERE/kl_persian_check.py" -rd base="$base" -rd res="$res" -rd pairs="$PAIRS" -rd tol=2 2>&1)"
  nb=$(echo "$r" | grep -c "BAD\|MISSING")
  if echo "$r" | grep -q "RESULT PASS"; then echo "[PASS] $name engine ($(echo "$r" | grep -c ' OK$') checks)"
  else echo "[FAIL] $name engine: $nb bad"; echo "$r" | grep -E "BAD|MISSING" | sed 's/^/    /'; fails=$((fails + nb)); fi
  for p in $PAIRS; do
    a="${p%%:*}"; b="${p##*:}"
    rr="$("$RC" "$base.oas" "$a/0" "$b/0" -seeds 2 2>&1)"; rcs=$?
    if [ $rcs -ne 0 ] || ! echo "$rr" | grep -q "RESULT mismatches=0"; then
      echo "[FAIL] $name RICTCMP $a/0 $b/0 rc=$rcs"; echo "$rr" | grep -E "equal=F|anomal|types|RESULT" | sed 's/trap_hsum.*equal/equal/; s/^/    /'
      fails=$((fails + 1))
    fi
  done
  echo "[DONE] $name RICTCMP ${PAIRS}"
done
echo "== persian: $fails failure(s) =="
exit "$fails"
