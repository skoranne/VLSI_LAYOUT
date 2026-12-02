#!/usr/bin/env bash
# DXF data lake regression: db_dxf2oasis / db_oasis2dxf (src/db/DXF_OASIS_SCHEMA.md).
#   run_dxf_lake.sh [--no-klayout] [--keep DIR] [extra.dxf ...]
# Corpus: the coverage set (gen_dxf_coverage.py: every section, table, entity kind, xdata,
# CRLF / unpadded / BOM / no final newline / bytes after EOF / mixed EOL / R12 / 50k-vertex
# HATCH), the 15 MEMS cases, Persian curvilinear designs, KLayout-written DXF, extra files.
# Per file:
#   1. DXF -> OASIS -> DXF is byte-identical;
#   2. OASIS -> DXF -> OASIS is byte-identical (deterministic writer);
#   3. KLayout reads the lake and writes it again; that file still gives the identical DXF;
#   4. MEMS / Persian: the region layers equal KLayout's own DXF import (kl_dxf_check.py, 3 dbu).
# Plus a mutation: a lake with one entity deleted (by KLayout) must make db_oasis2dxf fail.
# Exit status = number of failures.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DB="$HERE/../../db"
W="$DB/db_dxf2oasis"; R="$DB/db_oasis2dxf"
for t in "$W" "$R"; do [ -x "$t" ] || { echo "[FAIL] dxf lake: $t not built (make -C src/db db_dxf2oasis db_oasis2dxf)"; exit 1; }; done
klay=1; OUT=""; extra=()
while [ $# -gt 0 ]; do
  case "$1" in --no-klayout) klay=0;; --keep) OUT="$2"; shift;; *) extra+=("$1");; esac
  shift
done
command -v klayout > /dev/null || klay=0
if [ -z "$OUT" ]; then OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT; else mkdir -p "$OUT"; fi
mkdir -p "$OUT/cov" "$OUT/mems" "$OUT/persian" "$OUT/extra"
python3 "$HERE/gen_dxf_coverage.py" "$OUT/cov" || { echo "[FAIL] coverage generator"; exit 1; }
python3 "$HERE/../dxf/gen_mems_dxf.py" "$OUT/mems" > /dev/null || { echo "[FAIL] MEMS generator"; exit 1; }
python3 "$HERE/../curvi/gen_persian.py" "$OUT/persian" --fold 6,7,12 --rot 0,7.3 > /dev/null || { echo "[FAIL] Persian generator"; exit 1; }
for x in "${extra[@]+"${extra[@]}"}"; do cp "$x" "$OUT/extra/"; done
fails=0; n=0
check() {   # $1 = dxf, $2 = 1 for the KLayout region check
  local d="$1" b="${1%.dxf}" c; c="$(basename "$b")"
  local lm=(); [ -f "$b.layermap" ] && lm=(--layermap "$b.layermap")
  n=$((n + 1))
  if ! "$W" "$d" "$b.lake.oas" "${lm[@]}" > "$b.w.log" 2>&1; then echo "[FAIL] $c: db_dxf2oasis"; tail -2 "$b.w.log"; fails=$((fails + 1)); return; fi
  local st=""
  "$R" "$b.lake.oas" "$b.rt.dxf" > "$b.r.log" 2>&1 && cmp -s "$d" "$b.rt.dxf" || { st="$st dxf-roundtrip"; }
  "$W" "$b.rt.dxf" "$b.lake2.oas" "${lm[@]}" > /dev/null 2>&1 && cmp -s "$b.lake.oas" "$b.lake2.oas" || { st="$st oas-roundtrip"; }
  if [ $klay = 1 ]; then
    klayout -b -r "$HERE/kl_lake_tools.py" -rd mode=rewrite -rd src="$b.lake.oas" -rd dst="$b.kl.oas" > /dev/null 2>&1 &&
      "$R" "$b.kl.oas" "$b.klrt.dxf" > /dev/null 2>&1 && cmp -s "$d" "$b.klrt.dxf" || st="$st klayout-rewrite"
    if [ "$2" = 1 ]; then
      klayout -b -r "$HERE/../dxf/kl_dxf_check.py" -rd dxf="$d" -rd oas="$b.lake.oas" -rd map="$b.w.log" -rd tol=3 2>&1 |
        grep -q "KLDXF RESULT PASS" || st="$st klayout-region"
    fi
  fi
  local sz; sz=$(stat -c %s "$d"); local lz; lz=$(stat -c %s "$b.lake.oas")
  if [ -z "$st" ]; then echo "[PASS] $c ($sz -> $lz bytes, $(grep -o 'entities=[0-9]*' "$b.w.log" | head -1))"
  else echo "[FAIL] $c:$st"; cat "$b.r.log"; fails=$((fails + 1)); fi
}
for d in "$OUT"/cov/*.dxf; do check "$d" 0; done
for d in "$OUT"/mems/*.dxf "$OUT"/persian/*.dxf; do check "$d" 1; done
for d in "$OUT"/extra/*.dxf; do [ -f "$d" ] && check "$d" 0; done
if [ $klay = 1 ]; then
  # KLayout's own DXF writer (hierarchy, arrays, texts) as one more dialect
  cat > "$OUT/kl2dxf.py" <<'PY'
import pya
ly = pya.Layout(); ly.read(src)
o = pya.SaveLayoutOptions(); o.format = "DXF"
o.select_cell(ly.cell("*Model_Space").cell_index())   # DXF holds one top cell
ly.write(dst, o)
PY
  klayout -b -r "$OUT/kl2dxf.py" -rd src="$OUT/cov/cov_full.lake.oas" -rd dst="$OUT/extra/klayout_written.dxf" > /dev/null 2>&1 &&
    check "$OUT/extra/klayout_written.dxf" 0
  # mutation: one entity deleted by another tool -> db_oasis2dxf must report it
  klayout -b -r "$HERE/kl_lake_tools.py" -rd mode=drop -rd src="$OUT/cov/cov_full.lake.oas" -rd dst="$OUT/mut.oas" > /dev/null 2>&1
  if "$R" "$OUT/mut.oas" "$OUT/mut.dxf" > /dev/null 2>&1; then echo "[FAIL] mutation not detected"; fails=$((fails + 1))
  else echo "[PASS] mutation (deleted entity) detected"; fi
fi
echo "== dxf lake: $n file(s), $fails failure(s) =="
exit "$fails"
