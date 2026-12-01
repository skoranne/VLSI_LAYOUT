#!/usr/bin/env bash
# MAGPARSER on DXF designs (see README.md): every DXF layer loaded through `decl design d = f.dxf`
# must equal KLayout's region of the same loops exactly, and OR/AND/NOT/XOR between curvilinear
# layers of different drawings must match KLayout within 2 dbu. Exit status = number of failures.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
MP="${MAGPARSER_EXE:-$SRC/MAGPARSER.exe}"
D2O="${DXF2OAS_EXE:-$SRC/db/db_dxf2oas}"
for x in "$MP" "$D2O"; do [ -x "$x" ] || { echo "[FAIL] dxf-engine: $x not built"; exit 1; }; done
command -v klayout > /dev/null || { echo "[SKIP] dxf-engine: klayout not found"; exit 0; }
if [ -n "${DXF_OUT:-}" ]; then
  OUT="$DXF_OUT"; mkdir -p "$OUT"
else
  OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT
fi
[ -f "$OUT/comb_drive.dxf" ] || python3 "$HERE/gen_mems_dxf.py" "$OUT" > /dev/null
# pairs "caseA:LAYER_A caseB:LAYER_B" (B empty = single layer); every layer of every case is
# checked alone, plus overlapping curvilinear pairs from different drawings
PAIRS=()
for d in "$OUT"/*.dxf; do
  c="$(basename "$d" .dxf)"
  "$D2O" "$d" "$OUT/$c.oas" > "$OUT/$c.map" || { echo "[FAIL] db_dxf2oas $c"; exit 1; }
  for l in $(awk '/^LAYER/ {print $2}' "$OUT/$c.map"); do PAIRS+=("$c:$l -"); done
done
PAIRS+=("involute_gear:GEAR perforated_membrane:MEMBRANE" "spiral_inductor:COIL torsion_mirror:MIRROR"
        "insert_arrays:CELLS microfluidic_mixer:CHANNEL" "hatch_mixed_edges:HATCHED rational_spline_circle:RSPLINE"
        "allangle_polygons:NGONS microfluidic_mixer:CHANNEL" "ring_resonator:RING spiral_inductor:COIL"
        "serpentine_spring:SPRING comb_drive:ROTOR" "cantilever_elliptic_tip:BEAM insert_arrays:CELLS")
lnum() { awk -v n="$2" '$1 == "LAYER" && $2 == n {split($4, a, "/"); print a[1]}' "$OUT/$1.map"; }
fails=0; i=0
mkdir -p "$OUT/tmp"
for p in "${PAIRS[@]}"; do
  i=$((i + 1))
  A="${p%% *}"; B="${p##* }"
  ca="${A%%:*}"; la="$(lnum "$ca" "${A##*:}")"
  {
    echo "program dxf_engine_$i"
    echo "var temp_folder $OUT/tmp/"
    echo "var temporary_layers 2"
    echo "decl design a = $OUT/$ca.dxf"
    if [ "$B" != "-" ]; then cb="${B%%:*}"; lb="$(lnum "$cb" "${B##*:}")"; echo "decl design b = $OUT/$cb.dxf"; fi
    echo "decl memory m = nothing"
    echo "exec init m:nothing"
    echo "exec measure a:L${la}_D0"
    echo "exec oasout a:L${la}_D0 $OUT/r$i.oas 10 0"
    if [ "$B" != "-" ]; then
      echo "exec run m:o = a:L${la}_D0 + b:L${lb}_D0"
      echo "exec run m:n = a:L${la}_D0 * b:L${lb}_D0"
      echo "exec run m:d = a:L${la}_D0 @ b:L${lb}_D0"
      echo "exec run m:x = a:L${la}_D0 ^ b:L${lb}_D0"
      k=12; for r in o n d x; do echo "exec oasout m:$r $OUT/m${i}_$r.oas $k 0"; k=$((k + 1)); done
      echo "exec oasout b:L${lb}_D0 $OUT/b$i.oas 11 0"
    fi
    echo "end"
  } > "$OUT/e$i.ctr"
  ( cd "$SRC" && "$MP" "$OUT/e$i.ctr" 64 ) > "$OUT/e$i.log" 2>&1 || { echo "[FAIL] magparser $p (see $OUT/e$i.log)"; fails=$((fails + 1)); continue; }
  # merge the result files into one for the checker
  if [ "$B" != "-" ]; then
    klayout -b -r "$HERE/kl_merge_files.py" -rd o="$OUT/r$i.oas" \
      -rd files="$OUT/b$i.oas $OUT/m${i}_o.oas $OUT/m${i}_n.oas $OUT/m${i}_d.oas $OUT/m${i}_x.oas" > /dev/null 2>&1
    args=(-rd b="$OUT/$cb.oas" -rd bl="$lb")
  else
    args=(-rd b=)
  fi
  r="$(klayout -b -r "$HERE/kl_dxf_bool.py" -rd a="$OUT/$ca.oas" -rd al="$la" "${args[@]}" -rd res="$OUT/r$i.oas" -rd tol=2 2>&1)"
  if echo "$r" | grep -q "KLDXFBOOL RESULT PASS"; then
    echo "[PASS] $p $(grep '^MEASURE' "$OUT/e$i.log" | grep -o 'area=[0-9]*' | head -1)"
  else
    echo "[FAIL] $p"; echo "$r" | grep KLDXFBOOL | sed 's/^/    /'; fails=$((fails + 1))
  fi
done
echo "== dxf engine: ${#PAIRS[@]} checks, $fails failure(s) =="
exit "$fails"
