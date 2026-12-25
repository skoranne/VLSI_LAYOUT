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
#   M  the streaming / low-memory paths of db_def2oasis on bubblesort (db_oascheck, when built, reads
#      every lake record by record: signature, decode, reference ranges, lake counts):
#      --spill-mb 0 (the property-string arena mapped from a temporary file) gives oas1.oas byte for
#      byte, and so does any --threads N; --table-mb 0.001 (the PROPSTRING table cut into many CBLOCKs) reads back to the same DEF;
#      the DEF with NETS before COMPONENTS (two write scans) round-trips EQUAL
#   O  data/negorg: a macro with LEF ORIGIN -1 -2 placed in all 8 orientations: round trip, the
#      macro's lower-left corner on the DEF point (KLayout), and an XOR against KLayout's LEF/DEF
#      reader (kl_def2gds.py adds the ORIGIN that reader leaves out)
#   X  db_netxcheck (property cross-check of the data lake) on bubblesort's oas1.oas: the
#      DEF2OASIS file property; its known errors (DEF I/O pins on met1 over the cell rails:
#      11 shorts, VDD/VSS open, 34 clock-buffer power pins the DEF leaves unconnected); a mutant
#      (make_netx_mutant.py: one via removed from CLK, a CLK wire copied into EN_get) adds
#      SHORT CLK <-> EN_get on met2 and OPEN CLK with its GAP at the removed via; SDT_16 is clean.
#      With MAGPARSER=path/MAGPARSER.exe also CONNECT (automatic cross-check), exec netxcheck and
#      exec defcheck ... self.
#   1  SDT_16.def -> oas1.oas (connectivity check: every routed net is one component)
#   2  oas1.oas -> def2.def + LEFs; defdiff vs the original DEF and LEFs: EQUAL
#   3  def2.def + rebuilt LEFs -> oas2.oas: byte-identical to oas1.oas (geometry and properties)
#   4  (--klayout, ~11 min each, run in parallel) KLayout XOR, labels included, vs the flow's
#      SDT_16.klayout.gds: of oas1.oas, and of def2.def read by KLayout's own LEF/DEF reader
# Overrides: SDT16_DIR, SKY130_HD_IIC (the PDK files the flow used), KLAYOUT_HOME, MAGPARSER.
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
# ---- M: streaming / low-memory paths ----
w=$WORK/bubblesort; BS=$HERE/data/bubblesort.def.gz
d2o() { "$DB/db_def2oasis" "$1" "$2" $(lefs "$MINI") --cells "$MINI/sky130_fd_sc_hd.gds" --map "$MAP" "${@:3}"; }
if [ -x "$DB/db_oascheck" ]; then
  "$DB/db_oascheck" "$w/oas1.oas" > "$w/oascheck.log" 2>&1 && /usr/bin/grep -q "^PASS  DEF2OASIS property: 1132 nets, 1094 components, 70 pins = the records found" "$w/oascheck.log" \
      && pass "bubblesort db_oascheck: signature, records, references, 1132 nets, 1094 components, 70 pins" || fail "bubblesort db_oascheck ($w/oascheck.log)"
fi
same=1
for n in 1 2 16; do d2o "$BS" "$w/threads$n.oas" --threads $n > "$w/threads$n.log" 2>&1 && cmp -s "$w/oas1.oas" "$w/threads$n.oas" || same=0; done
[ $same = 1 ] && pass "bubblesort --threads 1, 2 and 16 byte-identical" || fail "bubblesort --threads ($w/threads*.log)"
d2o "$BS" "$w/spill.oas" --spill-mb 0 > "$w/spill.log" 2>&1 && cmp -s "$w/oas1.oas" "$w/spill.oas" \
    && pass "bubblesort --spill-mb 0 (file-mapped string arena) byte-identical" || fail "bubblesort --spill-mb 0 ($w/spill.log)"
d2o "$BS" "$w/split.oas" --spill-mb 0 --table-mb 0.001 > "$w/split.log" 2>&1 \
    && "$DB/db_oasis2def" "$w/split.oas" "$w/split.def" > "$w/split.o2d.log" 2>&1 && cmp -s "$w/def2.def" "$w/split.def" \
    && { [ ! -x "$DB/db_oascheck" ] || "$DB/db_oascheck" "$w/split.oas" > "$w/split.oascheck.log" 2>&1; } \
    && pass "bubblesort PROPSTRING table in many CBLOCKs reads back to the same DEF" || fail "bubblesort --table-mb ($w/split.log)"
python3 - "$BS" "$w/netsfirst.def" <<'PYEOF'
import gzip, re, sys
t = gzip.open(sys.argv[1], 'rt').read()
def cut(t, name):
    a = re.search(r'^%s \d+ ;' % name, t, re.M).start(); e = t.index('END %s' % name, a) + len('END %s\n' % name)
    return t[:a] + t[e:], t[a:e]
t, nets = cut(t, 'NETS'); t, comps = cut(t, 'COMPONENTS')
i = t.rindex('END DESIGN')
open(sys.argv[2], 'w').write(t[:i] + nets + comps + t[i:])
PYEOF
d2o "$w/netsfirst.def" "$w/netsfirst.oas" > "$w/netsfirst.log" 2>&1 \
    && "$DB/db_oasis2def" "$w/netsfirst.oas" "$w/netsfirst2.def" > "$w/netsfirst.o2d.log" 2>&1 \
    && python3 "$HERE/defdiff.py" "$w/netsfirst.def" "$w/netsfirst2.def" > "$w/netsfirst.diff" \
    && pass "bubblesort with NETS before COMPONENTS round trip EQUAL" || fail "bubblesort NETS before COMPONENTS ($w/netsfirst.log)"

if [ $KL = 1 ] && [ -x "$K" ]; then
  w=$WORK/bubblesort
  kl_xor_def "bubblesort KLayout XOR: DEF (KLayout LEF/DEF reader) vs oas1 = 0" "$HERE/data/bubblesort.def.gz" "$MINI" "$w/oas1.oas" mkBubblesort "$w/xor_def.log"
  kl_xor_def "bubblesort KLayout XOR: def2.def (KLayout LEF/DEF reader) vs oas1 = 0" "$w/def2.def" "$w/lef2" "$w/oas1.oas" mkBubblesort "$w/xor_def2.log"
fi

# ---- O: LEF ORIGIN != 0 (negorg: ORIGIN -1 -2, placed in all 8 orientations) ----
w=$WORK/negorg; mkdir -p "$w/lef2"; O=$HERE/data/negorg
"$DB/db_def2oasis" "$O/negtop.def" "$w/oas1.oas" --lef "$MINI/sky130_fd_sc_hd__nom.tlef" --lef "$O/negorg.lef" \
    --cells "$O/negorg.gds" --map "$MAP" > "$w/d2o_1.log" 2>&1 \
  && "$DB/db_oasis2def" "$w/oas1.oas" "$w/def2.def" --lef-dir "$w/lef2" > "$w/o2d.log" 2>&1 \
  && python3 "$HERE/defdiff.py" "$O/negtop.def" "$w/def2.def" > "$w/def2.diff" \
  && pass "negorg round trip EQUAL" || fail "negorg round trip ($w)"
if [ -x "$K" ]; then
  "$K" -b -r "$HERE/kl_origin_check.py" -rd layout="$w/oas1.oas" -rd def="$O/negtop.def" > "$w/origin.log" 2>&1
  /usr/bin/grep -q "ORIGIN CHECK: PASS" "$w/origin.log" && pass "negorg: macro lower-left on the DEF point in all 8 orientations" \
      || fail "negorg placement ($w/origin.log)"
  "$K" -b -r "$HERE/kl_def2gds.py" -rd def="$O/negtop.def" -rd lefs="$MINI/sky130_fd_sc_hd__nom.tlef,$O/negorg.lef" \
      -rd map="$MAP" -rd gds="$O/negorg.gds" -rd out="$w/kl.gds" > "$w/kl.read" 2>&1
  "$K" -b -r "$HERE/kl_xor.py" -rd a="$w/kl.gds" -rd b="$w/oas1.oas" -rd top_a=negtop -rd top_b=negtop > "$w/xor.log" 2>&1
  /usr/bin/grep -q "XOR RESULT: PASS" "$w/xor.log" && pass "negorg KLayout XOR (reference with the LEF ORIGIN correction) = 0" \
      || fail "negorg XOR ($w/xor.log)"
fi

# ---- X: db_netxcheck ----
nxcheck() {   # name oas expected-result-fields...
  local n=$1 oas=$2; shift 2
  "$DB/db_netxcheck" "$oas" "$WORK/$n.netx.oas" --csv "$WORK/$n.netx.csv" --lines 0 > "$WORK/$n.netx.log" 2>&1
  local rc=$? r
  r=$(/usr/bin/grep "^NETXCHECK RESULT:" "$WORK/$n.netx.log")
  [ $rc -le 1 ] || { fail "$n netxcheck failed ($WORK/$n.netx.log)"; return; }
  for f in "$@"; do
    case " $r " in *" $f "*) ;; *) fail "$n netxcheck: expected $f in: $r"; return;; esac
  done
  pass "$n netxcheck: $*"
}
nxrow() {     # name csv-row-prefix description
  /usr/bin/grep -q -- "$2" "$WORK/$1.netx.csv" && pass "$1 netxcheck reports $3" || fail "$1 netxcheck: missing $3 ($WORK/$1.netx.csv)"
}
B1=$WORK/bubblesort/oas1.oas
if [ -f "$B1" ]; then
  "$DB/db_netxcheck" "$B1" > "$WORK/netx_info.log" 2>&1
  /usr/bin/grep -q "^DEF2OASIS schema 3, written by db_def2oasis" "$WORK/netx_info.log" \
      && pass "bubblesort oas1 carries the DEF2OASIS file property (schema 3)" || fail "DEF2OASIS file property ($WORK/netx_info.log)"
  nxcheck bubblesort "$B1" shorts=11 opens=2 pin_conflicts=0 unconnected_pins=34
  nxrow bubblesort ",SHORT,_0799_,VSS,met1,met1,pin shape,cell _3114_ (sky130_fd_sc_hd__dfxtp_1),0.0000,38.1800,0.5950,38.3200," \
      "pin _0799_ over the VGND rail of _3114_ at (0, 38.18)-(0.595, 38.32)"
  nxrow bubblesort ",SHORT,put_1\[18\],internal node of _3116_ (sky130_fd_sc_hd__dfxtp_1),met1,met1,pin shape,.*,0.5700,47.0200,0.5950,47.1600,CELL_INTERNAL_NODE" \
      "pin put_1[18] on cell-internal metal of _3116_"
  python3 "$HERE/make_netx_mutant.py" "$HERE/data/bubblesort.def.gz" "$WORK/netx_mut.def" \
    && "$DB/db_def2oasis" "$WORK/netx_mut.def" "$WORK/netx_mut.oas" $(for l in "${LEFN[@]}"; do printf -- "--lef %s/%s " "$MINI" "$l"; done) \
         --cells "$MINI/sky130_fd_sc_hd.gds" --map "$MAP" > "$WORK/netx_mut.d2o.log" 2>&1 \
    || fail "mutant DEF -> OASIS ($WORK/netx_mut.d2o.log)"
  nxcheck mutant "$WORK/netx_mut.oas" shorts=12 opens=4 pin_conflicts=0
  nxrow mutant ",SHORT,CLK,EN_get,met2,met2,wire,wire,1.5400,82.7200,1.6800,84.9000,DIRECT" "SHORT CLK <-> EN_get on met2"
  nxrow mutant ",GAP,CLK,,met1,met2,.*,1.6100,84.8300,1.6100,84.8300," "OPEN CLK with its GAP at the removed via (1.61, 84.83)"
  nxrow mutant ",OPEN,EN_get," "OPEN EN_get (the copied wire)"
  if [ -n "${MAGPARSER:-}" ] && [ -x "$MAGPARSER" ]; then
    m=$WORK/netx_mp; mkdir -p "$m"; cp "$B1" "$m/bs.oas"; cp "$WORK/netx_mut.oas" "$m/mu.oas"
    printf '%s\n' "program netx" "var temp_folder $m" "decl design bs = bs.oas" "CONNECT STACK SKY130 bs" \
        "exec netxcheck bs bs_exec.oas" "exec defcheck bs:met1 self bsd" "decl design mu = mu.oas" "CONNECT STACK SKY130 mu" > "$m/netx.ctr"
    (cd "$m" && ulimit -s unlimited && OMP_STACKSIZE=1G "$MAGPARSER" netx.ctr 64 > netx.log 2>&1) || fail "MAGPARSER netx.ctr ($m/netx.log)"
    [ "$(/usr/bin/grep -c "NETXCHECK RESULT: shorts=11 .* opens=2 " "$m/netx.log")" = 3 ] && [ -s "$m/bs_netxcheck.oas" ] && [ -s "$m/bs_exec.oas" ] && [ -s "$m/bsd_netxcheck.oas" ] \
        && pass "MAGPARSER: CONNECT, exec netxcheck and exec defcheck self cross-check bubblesort" || fail "MAGPARSER netxcheck on bubblesort ($m/netx.log)"
    /usr/bin/grep -q "DEFCHECK RESULT: opens=2 shorts=1 misses=0" "$m/netx.log" && /usr/bin/grep -q "NETXCHECK RESULT: shorts=12 .* opens=4 " "$m/netx.log" && [ -s "$m/mu_netxcheck.oas" ] \
        && pass "MAGPARSER: CONNECT on the mutant finds its open and short" || fail "MAGPARSER netxcheck on the mutant ($m/netx.log)"
  fi
fi

P=$ROOTP
for f in "${LEFN[@]}" sky130_fd_sc_hd.gds; do [ -f "$P/$f" ] || { echo "SKIP: SDT_16 (missing $P/$f)"; SDT16_DIR=/nonexistent; }; done
if [ -f "$SDT16_DIR/def/SDT_16.def" ]; then
  roundtrip SDT_16 "$SDT16_DIR/def/SDT_16.def" --check-connectivity
  /usr/bin/grep -q " 0 not connected" "$WORK/SDT_16/d2o_1.log" && pass "SDT_16 every routed net connected" || fail "SDT_16 connectivity ($WORK/SDT_16/d2o_1.log)"
  nxcheck SDT_16 "$WORK/SDT_16/oas1.oas" shorts=0 opens=0 pin_conflicts=0 unconnected_pins=0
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
