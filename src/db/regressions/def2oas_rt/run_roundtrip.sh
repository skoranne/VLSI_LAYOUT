#!/bin/bash
# DEF -> OASIS -> DEF(+LEF) -> OASIS round trip for db_def2oasis / db_oasis2def.
#
#   bash run_roundtrip.sh [--klayout] [workdir]
#
# Cases (C and B need only the files in data/: sky130_mini is a cut of the SKY130 hd library,
# made by make_mini_lib.py, holding the cells those two DEFs use)
#   C  data/coverage.def (one of every LEF/DEF 5.8 construct): rewrite EQUAL, round trip EQUAL,
#      OAS1 and OAS2 byte-identical
#   B  data/bubblesort.def.gz (small routed SKY130 design: 1094 components, 1130 nets): the same
#      checks; with --klayout, KLayout's LEF/DEF reader reads the DEF and def2.def, and both
#      XOR to 0 against oas1.oas
#   1  SDT_16.def -> oas1.oas (connectivity check: every routed net is one component)
#   2  oas1.oas -> def2.def + LEFs; defdiff vs the original DEF and LEFs: EQUAL
#   3  def2.def + rebuilt LEFs -> oas2.oas: byte-identical to oas1.oas (geometry and properties)
#   4  (--klayout, ~11 min each, run in parallel) KLayout XOR, labels included, vs the flow's
#      SDT_16.klayout.gds: of oas1.oas, and of def2.def read by KLayout's own LEF/DEF reader
# Overrides: SDT16_DIR, SKY130_HD_IIC (the PDK files the flow used), KLAYOUT_HOME.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DB=$(cd "$HERE/../.." && pwd)
KL=0; WORK=""
for a in "$@"; do if [ "$a" = "--klayout" ]; then KL=1; else WORK=$a; fi; done
WORK=${WORK:-$(mktemp -d /tmp/def2oas_rt_XXXXXX)}
SDT16_DIR=${SDT16_DIR:-/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/SDT_16_FINAL/final}
P=${SKY130_HD_IIC:-/scratch1/skoranne/OSS_EDA_TOOLS/pdks/sky130A_iic2026.08}
KLAYOUT_HOME=${KLAYOUT_HOME:-/scratch1/skoranne/OSS_EDA_TOOLS/klayout-0.30.3/bin-release}
MAP=$HERE/data/sky130A.map
MINI=$HERE/data/sky130_mini
LEFN=(sky130_fd_sc_hd__nom.tlef sky130_ef_sc_hd.lef sky130_fd_sc_hd.lef)
for t in db_def2oasis db_oasis2def; do [ -x "$DB/$t" ] || { echo "FAIL: build $DB/$t first (make -C src/db $t)"; exit 1; }; done
lefs() { local d=$1; for l in "${LEFN[@]}"; do printf -- "--lef %s/%s " "$d" "$l"; done; }
echo "workdir: $WORK"
FAIL=0
pass() { echo "PASS  $*"; }
fail() { echo "FAIL  $*"; FAIL=$((FAIL+1)); }

export LD_LIBRARY_PATH="$KLAYOUT_HOME/:/usr/local/lib64/:/scratch1/skoranne/intel/oneapi/compiler/2025.0/lib:/scratch1/skoranne/intel/oneapi/tbb/2022.0/lib:/scratch1/skoranne/CAD/CONDA/envs/idp/lib:${LD_LIBRARY_PATH:-}"
K=$KLAYOUT_HOME/klayout

# one round trip: def -> oas1 -> def2 + lef2 -> oas2, with the library in $P
roundtrip() {   # name def [extra db_def2oasis args]
  local n=$1 def=$2 w=$WORK/$1
  mkdir -p "$w/lef2"
  "$DB/db_def2oasis" "$def" "$w/oas1.oas" $(lefs "$P") --cells "$P/sky130_fd_sc_hd.gds" --map "$MAP" \
      ${3:-} --rewrite-def "$w/rewrite.def" > "$w/d2o_1.log" 2>&1 || { fail "$n def -> oas1 ($w/d2o_1.log)"; return; }
  python3 "$HERE/defdiff.py" "$def" "$w/rewrite.def" > "$w/rewrite.diff" && pass "$n model rewrite EQUAL" || fail "$n model rewrite ($w/rewrite.diff)"
  "$DB/db_oasis2def" "$w/oas1.oas" "$w/def2.def" --lef-dir "$w/lef2" > "$w/o2d.log" 2>&1 || { fail "$n oas1 -> def2 ($w/o2d.log)"; return; }
  python3 "$HERE/defdiff.py" "$def" "$w/def2.def" > "$w/def2.diff" && pass "$n def2 EQUAL to the DEF" || fail "$n def2 ($w/def2.diff)"
  local ok=1
  for l in "${LEFN[@]}"; do python3 "$HERE/defdiff.py" --lef "$P/$l" "$w/lef2/$l" >> "$w/lef2.diff" || ok=0; done
  [ $ok = 1 ] && pass "$n rebuilt LEFs EQUAL" || fail "$n LEFs ($w/lef2.diff)"
  "$DB/db_def2oasis" "$w/def2.def" "$w/oas2.oas" $(lefs "$w/lef2") --cells "$P/sky130_fd_sc_hd.gds" --map "$MAP" > "$w/d2o_2.log" 2>&1 \
      || { fail "$n def2 -> oas2 ($w/d2o_2.log)"; return; }
  cmp -s "$w/oas1.oas" "$w/oas2.oas" && pass "$n oas1 and oas2 byte-identical" || fail "$n oas1 != oas2"
}

# KLayout reads a DEF with the LEFs of $P; per-layer XOR (labels too) of that against a layout
kl_xor_def() {   # what def lefdir layout top log
  local what=$1 def=$2 ld=$3 lay=$4 top=$5 log=$6
  "$K" -b -r "$HERE/kl_def2gds.py" -rd def="$def" -rd lefs="$(for l in "${LEFN[@]}"; do printf "%s/%s," "$ld" "$l"; done)" \
      -rd map="$MAP" -rd gds="$P/sky130_fd_sc_hd.gds" -rd out="$log.gds" > "$log.read" 2>&1 || { fail "KLayout cannot read $def ($log.read)"; return; }
  "$K" -b -r "$HERE/kl_xor.py" -rd a="$log.gds" -rd b="$lay" -rd top_a="$top" -rd top_b="$top" -rd labels=1 > "$log" 2>&1
  /usr/bin/grep -q "XOR RESULT: PASS" "$log" && pass "$what" || fail "$what ($log)"
}

ROOTP=$P
P=$MINI
roundtrip coverage "$HERE/data/coverage.def"
roundtrip bubblesort "$HERE/data/bubblesort.def.gz" --check-connectivity
# its DEF connects VDD/VSS only to the VPB/VNB pins (no LEF geometry), so those two show as open
[ "$(/usr/bin/grep "  open: net" "$WORK/bubblesort/d2o_1.log" | awk '{print $3}' | tr '\n' ' ')" = "VDD VSS " ] \
    && pass "bubblesort every routed signal net connected" || fail "bubblesort connectivity ($WORK/bubblesort/d2o_1.log)"
if [ $KL = 1 ] && [ -x "$K" ]; then
  w=$WORK/bubblesort
  kl_xor_def "bubblesort KLayout XOR: DEF (KLayout LEF/DEF reader) vs oas1 = 0" "$HERE/data/bubblesort.def.gz" "$MINI" "$w/oas1.oas" mkBubblesort "$w/xor_def.log"
  kl_xor_def "bubblesort KLayout XOR: def2.def (KLayout LEF/DEF reader) vs oas1 = 0" "$w/def2.def" "$w/lef2" "$w/oas1.oas" mkBubblesort "$w/xor_def2.log"
fi

P=$ROOTP
for f in "${LEFN[@]}" sky130_fd_sc_hd.gds; do [ -f "$P/$f" ] || { echo "SKIP: SDT_16 (missing $P/$f)"; SDT16_DIR=/nonexistent; }; done
if [ -f "$SDT16_DIR/def/SDT_16.def" ]; then
  roundtrip SDT_16 "$SDT16_DIR/def/SDT_16.def" --check-connectivity
  /usr/bin/grep -q " 0 not connected" "$WORK/SDT_16/d2o_1.log" && pass "SDT_16 every routed net connected" || fail "SDT_16 connectivity ($WORK/SDT_16/d2o_1.log)"
  if [ $KL = 1 ]; then
    R=$SDT16_DIR/klayout_gds/SDT_16.klayout.gds; w=$WORK/SDT_16
    "$K" -b -r "$HERE/kl_def2gds.py" -rd def="$w/def2.def" -rd lefs="$(for l in "${LEFN[@]}"; do printf "%s/lef2/%s," "$w" "$l"; done)" \
        -rd map="$MAP" -rd gds="$P/sky130_fd_sc_hd.gds" -rd out="$w/def2_kl.gds" > "$w/kl_def2gds.log" 2>&1 || fail "KLayout cannot read def2.def ($w/kl_def2gds.log)"
    "$K" -b -r "$HERE/kl_xor.py" -rd a="$w/oas1.oas" -rd b="$R" -rd top_a=SDT_16 -rd top_b=SDT_16 -rd labels=1 > "$w/xor_oas1.log" 2>&1 &
    "$K" -b -r "$HERE/kl_xor.py" -rd a="$w/def2_kl.gds" -rd b="$R" -rd top_a=SDT_16 -rd top_b=SDT_16 -rd labels=1 > "$w/xor_def2kl.log" 2>&1 &
    wait
    /usr/bin/grep -q "XOR RESULT: PASS" "$w/xor_oas1.log" && pass "KLayout XOR oas1 vs SDT_16.klayout.gds = 0" || fail "XOR oas1 ($w/xor_oas1.log)"
    /usr/bin/grep -q "XOR RESULT: PASS" "$w/xor_def2kl.log" && pass "KLayout XOR def2.def (KLayout LEF/DEF reader) vs SDT_16.klayout.gds = 0" || fail "XOR def2 ($w/xor_def2kl.log)"
  fi
else
  echo "SKIP: SDT_16 (missing $SDT16_DIR/def/SDT_16.def)"
fi
[ $FAIL = 0 ] && echo "def2oas_rt: PASS" || echo "def2oas_rt: FAIL ($FAIL)"
exit $FAIL
