#!/usr/bin/env bash
# JuliaXLS+Physical gate-level Verilog -> DEF, then DEF->OASIS(data lake)->DEF->Verilog.
# Checks: graph-isomorphism LVS + LEAN4 equivalence at DEF/OASIS/Verilog stages.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
DEF2OAS="$ROOT/src/db/db_def2oasis"
OAS2DEF="$ROOT/src/db/db_oasis2def"
DEF2V="$ROOT/src/db/db_def2verilog"
LVS="python3 $ROOT/src/db/db_vlog_lvs.py"
LEANCHECK="python3 $ROOT/src/db/db_vlog_lean_check.py"
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
BSC_JULIA="${BSC_JULIA:-$HOME/GITHUB/bsc_julia}"
LEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd.lef
TLEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd__nom.tlef
ELEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_ef_sc_hd.lef
TECH=$BSC_JULIA/tech/sky130_tech.json
TMP="${TMPDIR:-/tmp}/jlxls_lvs_$$"; mkdir -p "$TMP/lef_rt"
export PATH="$HOME/.elan/bin:$HOME/.juliaup/bin:$PATH"

[ -x "$JULIA" ] || { echo "SKIP: julia not found"; exit 0; }
[ -d "$BSC_JULIA" ] || { echo "SKIP: bsc_julia not found"; exit 0; }

cat > "$TMP/sky130_counter.v" << 'V'
module sky130_counter (clk, rst_n, q0, q1, q2, q3);
  input clk; input rst_n; output q0; output q1; output q2; output q3;
  wire n1, n2, n3, n4, n5, n6, n7, n8;
  sky130_fd_sc_hd__dfxtp_1 ff0 (.CLK(clk), .D(n1), .Q(q0));
  sky130_fd_sc_hd__dfxtp_1 ff1 (.CLK(clk), .D(n2), .Q(q1));
  sky130_fd_sc_hd__dfxtp_1 ff2 (.CLK(clk), .D(n3), .Q(q2));
  sky130_fd_sc_hd__dfxtp_1 ff3 (.CLK(clk), .D(n4), .Q(q3));
  sky130_fd_sc_hd__inv_1 inv0 (.A(q0), .Y(n1));
  sky130_fd_sc_hd__xor2_1 xor1 (.A(q0), .B(q1), .X(n5));
  sky130_fd_sc_hd__and2_1 and1 (.A(q0), .B(q1), .X(n6));
  sky130_fd_sc_hd__xor2_1 xor2 (.A(n6), .B(q2), .X(n2));
  sky130_fd_sc_hd__and2_1 and2 (.A(n6), .B(q2), .X(n7));
  sky130_fd_sc_hd__xor2_1 xor3 (.A(n7), .B(q3), .X(n3));
  sky130_fd_sc_hd__inv_1 invrst (.A(rst_n), .Y(n8));
  sky130_fd_sc_hd__conb_1 tie0 (.LO(n4));
endmodule
V

echo "== Stage1: JuliaXLS+Physical Verilog->DEF =="
"$JULIA" --project="$BSC_JULIA" "$ROOT/src/db/juliaxls_vlog2def.jl" "$TMP/sky130_counter.v" "$TECH" "$TMP/counter.def" 2>&1 | tail -1
echo "== Stage2: DEF->OASIS (data lake) =="
$DEF2OAS "$TMP/counter.def" "$TMP/counter.oas" --lef $TLEF --lef $LEF --lef $ELEF 2>&1 | tail -1
echo "== Stage3: OASIS->DEF =="
$OAS2DEF "$TMP/counter.oas" "$TMP/counter.rt.def" --lef-dir "$TMP/lef_rt" 2>&1 | tail -1
echo "== Stage4: DEF->gate-level Verilog =="
$DEF2V "$TMP/counter.rt.def" "$TMP/lef_rt/sky130_fd_sc_hd.lef" "$TMP/counter.rt.v" 2>&1 | tail -1
echo "== Stage5: DEF-stage netlist (JuliaXLS output normalized) =="
$DEF2V "$TMP/counter.def" "$LEF" "$TMP/counter.fromdef.v" 2>&1 | tail -1
echo "== LVS: JuliaXLS-DEF netlist vs OASIS-roundtrip netlist (isomorphism) =="
$LVS --lvs "$TMP/counter.fromdef.v" "$TMP/counter.rt.v"
echo "== LEAN4 equivalence =="
$LEANCHECK "$TMP/counter.fromdef.v" "$TMP/counter.rt.v" --out "$TMP/stage_equiv.lean" --run 2>&1 | tail -5
echo "OK"
