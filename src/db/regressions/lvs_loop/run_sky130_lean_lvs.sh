#!/usr/bin/env bash
# Sky130 gate-level netlist: Verilog -> DEF -> OASIS(data lake) -> DEF -> Verilog
# Checks: structural counts, graph-isomorphism LVS, LEAN4 equivalence certificate.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
DEF2OAS="$ROOT/src/db/db_def2oasis"
OAS2DEF="$ROOT/src/db/db_oasis2def"
DEF2V="$ROOT/src/db/db_def2verilog"
V2DEF="python3 $ROOT/src/db/db_vlog2def.py"
LVS="python3 $ROOT/src/db/db_vlog_lvs.py"
LEANCHECK="python3 $ROOT/src/db/db_vlog_lean_check.py"
LEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd.lef
TLEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd__nom.tlef
ELEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_ef_sc_hd.lef
TMP="${TMPDIR:-/tmp}/sky130_lvs_$$"; mkdir -p "$TMP/lef_rt"
export PATH="$HOME/.elan/bin:$PATH"

cat > "$TMP/sky130_counter.v" << 'V'
// gate-level sky130 counter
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

echo "== Verilog -> DEF =="
$V2DEF "$TMP/sky130_counter.v" "$TMP/counter.def" --lef $LEF --design sky130_counter
echo "== DEF -> OASIS (data lake) =="
$DEF2OAS "$TMP/counter.def" "$TMP/counter.oas" --lef $TLEF --lef $LEF --lef $ELEF 2>&1 | tail -1
echo "== OASIS -> DEF =="
$OAS2DEF "$TMP/counter.oas" "$TMP/counter.rt.def" --lef-dir "$TMP/lef_rt" 2>&1 | tail -1
echo "== DEF -> Verilog =="
$DEF2V "$TMP/counter.rt.def" "$TMP/lef_rt/sky130_fd_sc_hd.lef" "$TMP/counter.rt.v" 2>&1 | tail -1
echo "== LVS (graph isomorphism) =="
$LVS --lvs "$TMP/sky130_counter.v" "$TMP/counter.rt.v"
echo "== LEAN4 equivalence certificate =="
$LEANCHECK "$TMP/sky130_counter.v" "$TMP/counter.rt.v" --out "$TMP/counter_equiv.lean" --run 2>&1 | tail -10
echo "OK"
