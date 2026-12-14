#!/usr/bin/env bash
# Real Sky130 ALU4 gate-level: JuliaXLS+Physical Verilog->DEF -> DEF2OASIS -> OASIS2DEF -> Verilog.
# Checks: graph-isomorphism LVS + LEAN4 equivalence.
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
TMP="${TMPDIR:-/tmp}/sky130_alu4_$$"; mkdir -p "$TMP/lef_rt"
export PATH="$HOME/.elan/bin:$HOME/.juliaup/bin:$PATH"
[ -x "$JULIA" ] || { echo "SKIP: julia not found"; exit 0; }

cat > "$TMP/alu4.v" << 'V'
module alu4 (a0,a1,a2,a3,b0,b1,b2,b3,op0,op1,y0,y1,y2,y3,cout);
  input a0,a1,a2,a3,b0,b1,b2,b3,op0,op1;
  output y0,y1,y2,y3,cout;
  wire n1,n2,n3,n4,n5,n6,n7,n8,n9,n10,n11,n12,n13,n14,n15,n16,n17,n18,n19,n20;
  sky130_fd_sc_hd__xor2_1 x0 (.A(a0),.B(b0),.X(n1));
  sky130_fd_sc_hd__and2_1 a0g (.A(a0),.B(b0),.X(n2));
  sky130_fd_sc_hd__xor2_1 x1 (.A(a1),.B(b1),.X(n3));
  sky130_fd_sc_hd__and2_1 a1g (.A(a1),.B(b1),.X(n4));
  sky130_fd_sc_hd__xor2_1 x2 (.A(a2),.B(b2),.X(n5));
  sky130_fd_sc_hd__and2_1 a2g (.A(a2),.B(b2),.X(n6));
  sky130_fd_sc_hd__xor2_1 x3 (.A(a3),.B(b3),.X(n7));
  sky130_fd_sc_hd__and2_1 a3g (.A(a3),.B(b3),.X(n8));
  sky130_fd_sc_hd__xor2_1 s0 (.A(n1),.B(op0),.X(n9));
  sky130_fd_sc_hd__and2_1 c0 (.A(n1),.B(op0),.X(n10));
  sky130_fd_sc_hd__or2_1  c0b (.A(n10),.B(n2),.X(n11));
  sky130_fd_sc_hd__xor2_1 s1 (.A(n3),.B(n11),.X(n12));
  sky130_fd_sc_hd__and2_1 c1 (.A(n3),.B(n11),.X(n13));
  sky130_fd_sc_hd__or2_1  c1b (.A(n13),.B(n4),.X(n14));
  sky130_fd_sc_hd__xor2_1 s2 (.A(n5),.B(n14),.X(n15));
  sky130_fd_sc_hd__and2_1 c2 (.A(n5),.B(n14),.X(n16));
  sky130_fd_sc_hd__or2_1  c2b (.A(n16),.B(n6),.X(n17));
  sky130_fd_sc_hd__xor2_1 s3 (.A(n7),.B(n17),.X(n18));
  sky130_fd_sc_hd__and2_1 c3 (.A(n7),.B(n17),.X(n19));
  sky130_fd_sc_hd__or2_1  c3b (.A(n19),.B(n8),.X(cout));
  sky130_fd_sc_hd__inv_1  iop (.A(op1),.Y(n20));
  sky130_fd_sc_hd__mux2_1 m0 (.A0(n9),.A1(n1),.S(n20),.X(y0));
  sky130_fd_sc_hd__mux2_1 m1 (.A0(n12),.A1(n3),.S(n20),.X(y1));
  sky130_fd_sc_hd__mux2_1 m2 (.A0(n15),.A1(n5),.S(n20),.X(y2));
  sky130_fd_sc_hd__mux2_1 m3 (.A0(n18),.A1(n7),.S(n20),.X(y3));
endmodule
V

echo "== Stage1: JuliaXLS+Physical Verilog->DEF =="
"$JULIA" --project="$BSC_JULIA" "$ROOT/src/db/juliaxls_vlog2def.jl" "$TMP/alu4.v" "$TECH" "$TMP/alu4.def" 2>&1 | tail -1
echo "== Stage2: DEF->OASIS (data lake) =="
$DEF2OAS "$TMP/alu4.def" "$TMP/alu4.oas" --lef $TLEF --lef $LEF --lef $ELEF 2>&1 | tail -1
echo "== Stage3: OASIS->DEF =="
$OAS2DEF "$TMP/alu4.oas" "$TMP/alu4.rt.def" --lef-dir "$TMP/lef_rt" 2>&1 | tail -1
echo "== Stage4: DEF->gate-level Verilog =="
$DEF2V "$TMP/alu4.rt.def" "$TMP/lef_rt/sky130_fd_sc_hd.lef" "$TMP/alu4.rt.v" 2>&1 | tail -1
$DEF2V "$TMP/alu4.def" "$LEF" "$TMP/alu4.fromdef.v" 2>&1 | tail -1
echo "== LVS (graph isomorphism) =="
$LVS --lvs "$TMP/alu4.fromdef.v" "$TMP/alu4.rt.v"
echo "== LEAN4 equivalence =="
$LEANCHECK "$TMP/alu4.fromdef.v" "$TMP/alu4.rt.v" --out "$TMP/alu4_equiv.lean" --run 2>&1 | tail -5
echo "OK"
