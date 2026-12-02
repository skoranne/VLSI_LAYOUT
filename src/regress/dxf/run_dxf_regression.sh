#!/usr/bin/env bash
# DXF reader regression (see README.md). Generates the MEMS cases, checks db_dxf2oas against
# the exact truth (check_dxf.py) and, unless --no-klayout or KLayout is missing, against
# KLayout's own DXF importer (kl_dxf_check.py). Exit status = number of failures.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
EXE="${DXF2OAS_EXE:-$HERE/../../db/db_dxf2oas}"
if [ ! -x "$EXE" ]; then
  echo "[FAIL] dxf: $EXE not built (make -C src/db db_dxf2oas)"; exit 1
fi
if [ -n "${DXF_OUT:-}" ]; then
  OUT="$DXF_OUT"; mkdir -p "$OUT"
else
  OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT
fi
python3 "$HERE/gen_mems_dxf.py" "$OUT" > /dev/null || { echo "[FAIL] dxf: generator"; exit 1; }
python3 "$HERE/check_dxf.py" "$OUT" --exe "$EXE"
fails=$?
if [ "${1:-}" != "--no-klayout" ] && command -v klayout > /dev/null; then
  for d in "$OUT"/*.dxf; do
    c="$(basename "$d" .dxf)"
    "$EXE" "$d" "$OUT/$c.oas" > "$OUT/$c.map"
    r="$(klayout -b -r "$HERE/kl_dxf_check.py" -rd dxf="$d" -rd oas="$OUT/$c.oas" -rd map="$OUT/$c.map" -rd tol=3 2>&1)"
    if echo "$r" | grep -q "KLDXF RESULT PASS"; then
      echo "[PASS] klayout $c"
    else
      echo "[FAIL] klayout $c"; echo "$r" | grep KLDXF | sed 's/^/    /'
      fails=$((fails + 1))
    fi
  done
fi
echo "== dxf regression: $fails failure(s) =="
exit "$fails"
