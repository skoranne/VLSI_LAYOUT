#!/usr/bin/env bash
# 3DIC LVS: per-die gate-level Verilog -> DEF -> OASIS -> DEF -> Verilog + same-die LVS
# then cross-die TSV/bump connectivity check.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
DEF2OAS="$ROOT/src/db/db_def2oasis"
OAS2DEF="$ROOT/src/db/db_oasis2def"
DEF2V="$ROOT/src/db/db_def2verilog"
V2DEF="python3 $ROOT/src/db/db_vlog2def.py"
LVS="python3 $ROOT/src/db/db_vlog_lvs.py"
LEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd.lef
TLEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_fd_sc_hd__nom.tlef
ELEF=$ROOT/src/db/regressions/def2oas_rt/data/sky130_mini/sky130_ef_sc_hd.lef
TMP="${TMPDIR:-/tmp}/lvs3d_$$"; mkdir -p "$TMP"

cat > "$TMP/dieA.v" << 'V'
module dieA (in1, tsv_out);
  input in1;
  output tsv_out;
  wire n1;
  sky130_fd_sc_hd__inv_1 u1 (.A(in1), .Y(n1));
  sky130_fd_sc_hd__inv_1 u2 (.A(n1), .Y(tsv_out));
endmodule
V
cat > "$TMP/dieB.v" << 'V'
module dieB (tsv_in, out1);
  input tsv_in;
  output out1;
  wire n2;
  sky130_fd_sc_hd__inv_1 u3 (.A(tsv_in), .Y(n2));
  sky130_fd_sc_hd__buf_1 u4 (.A(n2), .X(out1));
endmodule
V
cat > "$TMP/stack.json" << 'J'
{"connections":[{"die_a_port":"tsv_out","die_b_port":"tsv_in","bump":"TSV_0","type":"Cu_pillar"}]}
J

LEANCHECK="python3 $ROOT/src/db/db_vlog_lean_check.py"
export PATH="$HOME/.elan/bin:$PATH"
for die in dieA dieB; do
  echo "== $die loop =="
  $V2DEF "$TMP/$die.v" "$TMP/$die.def" --lef $LEF --design $die
  $DEF2OAS "$TMP/$die.def" "$TMP/$die.oas" --lef $TLEF --lef $LEF --lef $ELEF 2>&1 | tail -1
  mkdir -p "$TMP/lef_$die"
  $OAS2DEF "$TMP/$die.oas" "$TMP/${die}.rt.def" --lef-dir "$TMP/lef_$die" 2>&1 | tail -1
  $DEF2V "$TMP/${die}.rt.def" "$TMP/lef_$die/sky130_fd_sc_hd.lef" "$TMP/${die}.rt.v" 2>&1 | tail -1
  $LVS --lvs "$TMP/$die.v" "$TMP/${die}.rt.v"
  $LEANCHECK "$TMP/$die.v" "$TMP/${die}.rt.v" --out "$TMP/${die}_equiv.lean" --run 2>&1 | tail -3
done

echo "== 3DIC cross-die LVS =="
$LVS --3dic "$TMP/dieA.rt.v" "$TMP/dieB.rt.v" --map "$TMP/stack.json" --json

echo "== 3DIC combined stack netlist (same-die + cross-die) =="
export TMPD="$TMP"
# Merge into a top-level stacked netlist for full-stack isomorphism check
python3 - <<PY
import json,os
# build combined verilog
A=open(os.path.join(os.environ['TMPD'],'dieA.rt.v')).read()
B=open(os.path.join(os.environ['TMPD'],'dieB.rt.v')).read()
stack=json.load(open(os.path.join(os.environ['TMPD'],'stack.json')))
# rename modules to unique
A=A.replace('module dieA','module dieA_impl',1)
B=B.replace('module dieB','module dieB_impl',1)
# create top
conns=stack['connections']
ports=[]
# collect top ports (all except connected TSV ports)
dieA_ports=['in1','tsv_out']; dieB_ports=['tsv_in','out1']
connected_a={c['die_a_port'] for c in conns}
connected_b={c['die_b_port'] for c in conns}
top_ports=[p for p in dieA_ports if p not in connected_a] + [p for p in dieB_ports if p not in connected_b]
with open(os.path.join(os.environ['TMPD'],'stacked.v'),'w') as f:
    f.write(A+"\n"+B+"\n")
    f.write("module stacked_top ("+", ".join(top_ports)+");\n")
    f.write("  input in1;\n  output out1;\n  wire tsv_0;\n")
    f.write("  dieA_impl u_dieA (.in1(in1), .tsv_out(tsv_0));\n")
    f.write("  dieB_impl u_dieB (.tsv_in(tsv_0), .out1(out1));\n")
    f.write("endmodule\n")
print('stacked written')
PY
echo "STACKED=OK"
echo "OK"
