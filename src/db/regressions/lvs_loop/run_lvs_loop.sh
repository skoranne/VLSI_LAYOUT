#!/usr/bin/env bash
# Gate-level netlist loop: DEF -> OASIS (DEF2OASIS data lake) -> DEF (OASIS2DEF) -> Verilog.
# Checks: round-trip DEF netlist equivalence (normalized), component/net/port counts.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
DEF2OAS="$ROOT/src/db/db_def2oasis"
OAS2DEF="$ROOT/src/db/db_oasis2def"
DEF2V="$ROOT/src/db/db_def2verilog"
TMP="${TMPDIR:-/tmp}/lvs_loop_$$"
mkdir -p "$TMP/lef_rt"

DEF="$ROOT/src/db/regressions/def2oas_rt/data/coverage.def"
LEFS=(--lef "$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd__nom.tlef"
      --lef "$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd.lef"
      --lef "$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_ef_sc_hd.lef")

echo "== DEF -> Verilog (golden) =="
$DEF2V "$DEF" "$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd.lef" "$TMP/gold.v"
grep -c '^  sky130_' "$TMP/gold.v" | xargs echo "  instances:"

echo "== DEF -> OASIS =="
$DEF2OAS "$DEF" "$TMP/out.oas" "${LEFS[@]}" 2>&1 | tail -1

echo "== OASIS -> DEF =="
$OAS2DEF "$TMP/out.oas" "$TMP/rt.def" --lef-dir "$TMP/lef_rt" 2>&1 | tail -1

echo "== OASIS/DEF roundtrip -> Verilog =="
$DEF2V "$TMP/rt.def" "$TMP/lef_rt/sky130_fd_sc_hd.lef" "$TMP/rt.v"
grep -c '^  sky130_' "$TMP/rt.v" | xargs echo "  instances:"

echo "== Netlist equivalence (normalized diff, ignore source comment) =="
sed 's|^// source:.*|// source: SRC|' "$TMP/gold.v" > "$TMP/gold.norm.v"
sed 's|^// source:.*|// source: SRC|' "$TMP/rt.v" > "$TMP/rt.norm.v"
if diff -u "$TMP/gold.norm.v" "$TMP/rt.norm.v"; then
  echo "NETLIST_EQUIV=PASS"
else
  echo "NETLIST_EQUIV=FAIL"
  exit 1
fi

echo "== Structural counts =="
gold_c=$(grep -c '^  sky130_' "$TMP/gold.v")
rt_c=$(grep -c '^  sky130_' "$TMP/rt.v")
gold_n=$(grep -c '^  wire ' "$TMP/gold.v")
rt_n=$(grep -c '^  wire ' "$TMP/rt.v")
gold_p=$(grep -E '^  (input|output|inout) ' "$TMP/gold.v" | wc -l)
rt_p=$(grep -E '^  (input|output|inout) ' "$TMP/rt.v" | wc -l)
echo "  comps gold=$gold_c rt=$rt_c  nets gold=$gold_n rt=$rt_n  ports gold=$gold_p rt=$rt_p"
test "$gold_c" = "$rt_c" && test "$gold_n" = "$rt_n" && test "$gold_p" = "$rt_p"
echo "COUNTS=PASS"
echo "OK"
