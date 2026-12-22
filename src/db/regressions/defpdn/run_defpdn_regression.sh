#!/usr/bin/env bash
# db_defpdn: the SKY130HD power grid written into a DEF.
#
#   bash run_defpdn_regression.sh [MAGPARSER.exe] [workdir]
#
#   1  against OpenROAD: the grid for pdngen's test floorplan (src/pdn/test/sky130_gcd/floorplan.def,
#      core_grid_offset_strap.tcl) is pdngen's own result core_grid_offset_strap.defok, wire for wire
#      and via for via; the rest of the DEF is untouched.  The array form (--arrays), read into a
#      lake, XORs to zero in KLayout against that golden DEF read by KLayout's LEF/DEF reader.
#      Needs an OpenROAD source tree (OPENROAD_PDN_TEST, default ~/OpenROAD/src/pdn/test); skipped
#      without one.
#   2  a floorplan made here (30 rows, an old li1 supply and a clock special net): the old supply
#      wires go, the other special net stays, one rail per row boundary with ground under the N
#      rows; both forms round-trip through the lake (defdiff EQUAL) and XOR to zero against each
#      other and against the plain form read by KLayout's LEF/DEF reader; running the tool on its
#      own output changes nothing.
#   3  (with MAGPARSER.exe) MAGPARSER's merged area of every layer of the array lake (--flat) is
#      KLayout's; in the default hierarchical execution (the vias are placed cells) no cut lies
#      outside either of its metals.  An operation whose operands lie mostly in the top cell, or
#      whose owner layer's top-level boxes (the straps) lie over the other layer's boxes below
#      (the via pads), goes back to the flat path (HIERBOOL_ROOT_FLAT, decided from the statistics
#      taken at load, without opening the file again); the others stay hierarchical.
# Overrides: KLAYOUT (default: klayout on PATH), OPENROAD_PDN_TEST.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); DB=$(cd "$HERE/../.." && pwd); RT=$HERE/../def2oas_rt
MP=""; WORK=""
for a in "$@"; do case "$a" in *.exe) MP=$a;; *) WORK=$a;; esac; done
WORK=${WORK:-$(mktemp -d)}; mkdir -p "$WORK"; WORK=$(cd "$WORK" && pwd)
K=${KLAYOUT:-$(command -v klayout || true)}
OR=${OPENROAD_PDN_TEST:-$HOME/OpenROAD/src/pdn/test}
TLEF=$RT/data/sky130_mini/sky130_fd_sc_hd__nom.tlef; MAP=$RT/data/sky130A.map
for t in db_defpdn db_def2oasis db_oasis2def; do [ -x "$DB/$t" ] || { echo "FAIL: build $DB/$t first (make -C src/db $t)"; exit 1; }; done
[ -n "$K" ] && [ -x "$K" ] || { echo "FAIL: no klayout (set KLAYOUT)"; exit 1; }
nfail=0
ok() { echo "PASS: $1"; }
fail() { echo "FAIL: $1"; nfail=$((nfail + 1)); }
pg_only() {   # in out: the DEF without COMPONENTS / PINS / NETS
    python3 - "$1" "$2" <<'PY'
import sys
out, skip = [], None
for l in open(sys.argv[1]):
    k = l.split()
    if skip:
        if len(k) >= 2 and k[0] == "END" and k[1] == skip:
            skip = None
        continue
    if k and k[0] in ("COMPONENTS", "PINS", "NETS"):
        skip = k[0]
        continue
    out.append(l)
open(sys.argv[2], "w").write("".join(out))
PY
}
lake() { "$DB/db_def2oasis" "$1" "$2" --lef "$3" --map "$MAP" > "$2.log" 2>&1 && ! /usr/bin/grep -q "^ERROR\|error(s)" "$2.log"; }
xor0() { "$K" -b -r "$RT/kl_xor.py" -rd a="$1" -rd b="$2" > "$3" 2>&1; /usr/bin/grep -q "XOR RESULT: PASS" "$3"; }
kl_def() { "$K" -b -r "$RT/kl_def2gds.py" -rd def="$1" -rd lefs="$2" -rd map="$MAP" -rd gds= -rd out="$3" > "$3.log" 2>&1; }

# ---- 1: OpenROAD's pdngen
if [ -f "$OR/sky130_gcd/floorplan.def" ] && [ -f "$OR/core_grid_offset_strap.defok" ]; then
    w=$WORK/openroad; mkdir -p "$w"; FP=$OR/sky130_gcd/floorplan.def; GOLD=$OR/core_grid_offset_strap.defok; OTLEF=$OR/sky130hd/sky130hd.tlef
    A="--power VDD:VPWR --ground VSS:VGND --vpitch 22.44 --voffset 11.44 --hpitch 22.44 --hoffset 11.22"
    "$DB/db_defpdn" "$FP" "$w/plain.def" $A > "$w/plain.log" 2>&1 && python3 "$HERE/specialnets_cmp.py" "$w/plain.def" "$GOLD" > "$w/cmp.log" 2>&1 \
        && ok "grid equals pdngen's core_grid_offset_strap.defok ($(/usr/bin/grep -c . "$w/cmp.log") sections)" || fail "grid differs from pdngen's ($w/cmp.log)"
    diff -q <(sed '/^VIAS/,/^END VIAS/d;/^SPECIALNETS/,/^END SPECIALNETS/d' "$w/plain.def") "$FP" > /dev/null && ok "rest of the DEF untouched" || fail "rest of the DEF changed"
    "$DB/db_defpdn" "$FP" "$w/arr.def" $A --arrays > "$w/arr.log" 2>&1
    pg_only "$GOLD" "$w/gold_pg.def"; pg_only "$w/arr.def" "$w/arr_pg.def"
    lake "$w/arr_pg.def" "$w/arr_pg.oas" "$OTLEF" && kl_def "$w/gold_pg.def" "$OTLEF" "$w/gold_kl.gds" && xor0 "$w/gold_kl.gds" "$w/arr_pg.oas" "$w/xor.log" \
        && ok "array lake XOR pdngen's DEF (KLayout LEF/DEF reader) = 0" || fail "array lake differs from pdngen's DEF ($w/xor.log)"
else
    echo "SKIP: no OpenROAD pdn tests under $OR (set OPENROAD_PDN_TEST)"
fi

# ---- 2: a floorplan with an old supply and another special net
w=$WORK/own; mkdir -p "$w"
python3 - "$w/fp.def" <<'PY'
import sys
rows, sites, x0, y0 = 30, 400, 5520, 10880
o = ["VERSION 5.8 ;", 'DIVIDERCHAR "/" ;', 'BUSBITCHARS "[]" ;', "DESIGN pdn_t ;", "UNITS DISTANCE MICRONS 1000 ;",
     "DIEAREA ( 0 0 ) ( %d %d ) ;" % (2 * x0 + sites * 460, 2 * y0 + rows * 2720)]
for r in range(rows):
    o.append("ROW ROW_%d unithd %d %d %s DO %d BY 1 STEP 460 0 ;" % (r, x0, y0 + r * 2720, "N" if r % 2 == 0 else "FS", sites))
o += ["COMPONENTS 0 ;", "END COMPONENTS", "SPECIALNETS 3 ;",
      " - VPWR ( * VPWR ) + USE POWER", "   + ROUTED li1 480 ( %d %d ) ( %d %d )" % (x0, y0, x0 + sites * 460, y0),
      "   NEW li1 480 ( %d %d ) ( %d %d ) ;" % (x0, y0 + 27200, x0 + sites * 460, y0 + 27200),
      " - clk_spine + USE CLOCK", "   + ROUTED met3 600 + SHAPE STRIPE ( %d 20000 ) ( %d 60000 ) ;" % (x0 + 20010, x0 + 20010),
      " - VGND ( * VGND ) + USE GROUND", "   + ROUTED li1 480 ( %d %d ) ( %d %d ) ;" % (x0, y0 + 13600, x0 + sites * 460, y0 + 13600),
      "END SPECIALNETS", "NETS 0 ;", "END NETS", "END DESIGN"]
open(sys.argv[1], "w").write("\n".join(o) + "\n")
PY
"$DB/db_defpdn" "$w/fp.def" "$w/plain.def" > "$w/plain.log" 2>&1 && "$DB/db_defpdn" "$w/fp.def" "$w/arr.def" --arrays > "$w/arr.log" 2>&1 || fail "db_defpdn ($w/plain.log)"
/usr/bin/grep -q "removed 3 supply wires" "$w/plain.log" && ! /usr/bin/grep -q " li1 " "$w/plain.def" && /usr/bin/grep -q "met3 600 + SHAPE STRIPE ( 25530 20000 ) ( 25530 60000 )" "$w/plain.def" \
    && /usr/bin/grep -q "^SPECIALNETS 3 ;" "$w/plain.def" && ok "old supply wires removed, other special net kept" || fail "special nets not rewritten as expected ($w/plain.def)"
[ "$(/usr/bin/grep -c "SHAPE FOLLOWPIN" "$w/plain.def")" = 31 ] && /usr/bin/grep -A40 -- "- VGND" "$w/plain.def" | /usr/bin/grep -q "FOLLOWPIN ( 5520 10880 )" \
    && ok "31 rails for 30 rows, ground under the first N row" || fail "rails ($w/plain.def)"
for n in plain arr; do
    mkdir -p "$w/lef_$n"
    lake "$w/$n.def" "$w/$n.oas" "$TLEF" && "$DB/db_oasis2def" "$w/$n.oas" "$w/${n}_rt.def" --lef-dir "$w/lef_$n" > "$w/${n}_rt.log" 2>&1 \
        && python3 "$RT/defdiff.py" "$w/$n.def" "$w/${n}_rt.def" 2>&1 | /usr/bin/grep -q "^EQUAL" && ok "$n form: lake round trip EQUAL" || fail "$n form: lake round trip ($w/$n.oas.log)"
done
xor0 "$w/plain.oas" "$w/arr.oas" "$w/xor_forms.log" && ok "plain and array lakes XOR = 0" || fail "plain and array lakes differ ($w/xor_forms.log)"
kl_def "$w/plain.def" "$TLEF" "$w/plain_kl.gds" && xor0 "$w/plain_kl.gds" "$w/arr.oas" "$w/xor_kl.log" \
    && ok "array lake XOR the plain DEF (KLayout LEF/DEF reader) = 0" || fail "array lake differs from KLayout's reading of the plain DEF ($w/xor_kl.log)"
"$DB/db_defpdn" "$w/arr.def" "$w/arr2.def" --arrays > "$w/arr2.log" 2>&1 && cmp -s "$w/arr.def" "$w/arr2.def" && ok "running it again changes nothing" || fail "not idempotent"

# ---- 3: MAGPARSER
if [ -n "$MP" ]; then
    w=$WORK/mp; mkdir -p "$w/tmp"
    "$K" -b -r "$HERE/kl_areas.py" -rd inp="$WORK/own/arr.oas" > "$w/kl.txt" 2> "$w/kl.err"
    hdr() { echo "program defpdn"; echo "var temp_folder $w/tmp/"; echo "decl design lk = $WORK/own/arr.oas"; echo "decl memory t = nothing"; echo "exec init t:nothing"; }
    # flat: the merged area of every layer
    { hdr; while read -r l _; do echo "exec run t:$l = lk:$l + lk:$l"; done < "$w/kl.txt"; echo "end"; } > "$w/area.ctr"
    (cd "$w" && MAGPARSER_LAYER_DIGEST=1 "$MP" area.ctr 64 --flat > area.log 2> area.err)
    n=0; bad=0
    while read -r l a; do
        n=$((n + 1)); m=$(/usr/bin/grep "LAYER_DIGEST.*layer=t:MTL_$l " "$w/area.log" | sed 's/.*area=\([0-9]*\).*/\1/')
        [ "$m" = "$a" ] || { bad=$((bad + 1)); echo "    $l: MAGPARSER ${m:-none} KLayout $a"; }
    done < "$w/kl.txt"
    [ "$n" -ge 9 ] && [ "$bad" = 0 ] && ok "MAGPARSER (flat) merged area = KLayout on $n layers" || fail "MAGPARSER areas ($bad of $n layers differ, $w/area.log)"
    # default (hierarchical: the vias are placed cells): no cut outside its two metals
    { hdr; for c in 68:68:69 69:69:70 70:70:71 71:71:72; do IFS=: read -r cut lo hi <<< "$c"
        echo "exec run t:lo$cut = lk:L${cut}_D44 @ lk:L${lo}_D20"; echo "exec run t:hi$cut = lk:L${cut}_D44 @ lk:L${hi}_D20"; done; echo "end"; } > "$w/encl.ctr"
    (cd "$w" && MAGPARSER_LAYER_DIGEST=1 "$MP" encl.ctr 64 > encl.log 2> encl.err)
    [ "$(/usr/bin/grep -c "LAYER_DIGEST.* n=0 area=0 " "$w/encl.log")" = 8 ] && /usr/bin/grep -q "hierarchical boolean applied" "$w/encl.log" \
        && ok "MAGPARSER (hierarchical): every cut inside both of its metals (8 NOTs empty)" || fail "MAGPARSER cut enclosure ($w/encl.log)"
    # a top-heavy operation goes back to the flat path (rule of hierbool_lib.cpp, threshold lowered to 1 box)
    { hdr; echo "exec run t:o = lk:L235_D4 + lk:L235_D4"; echo "exec run t:n = lk:L71_D20 @ lk:L71_D20"; echo "exec run t:e = lk:L71_D44 @ lk:L72_D20"; echo "end"; } > "$w/top.ctr"
    (cd "$w" && HIERBOOL_ROOT_FLAT=1 MAGPARSER_LAYER_DIGEST=1 "$MP" top.ctr 64 > top.log 2> top.err)
    a=$(/usr/bin/grep "^L235_D4 " "$w/kl.txt" | cut -d' ' -f2)
    /usr/bin/grep -q "the top cell itself holds 2 of 2 operand boxes" "$w/top.log" && /usr/bin/grep -q "layer=t:MTL_o .*area=$a " "$w/top.log" \
        && /usr/bin/grep -q "own 71/20 boxes lie over 240 of the 240 boxes of 71/20 in the cells below" "$w/top.log" && /usr/bin/grep -q "layer=t:MTL_n n=0 area=0 " "$w/top.log" \
        && [ "$(/usr/bin/grep -c "hierarchical boolean applied" "$w/top.log")" = 1 ] && /usr/bin/grep -q "layer=t:MTL_e n=0 area=0 " "$w/top.log" \
        && ok "MAGPARSER: top-heavy and strap-over-pads operations handed to the flat path from the load statistics, the cut check stays hierarchical" || fail "flat fallback ($w/top.log)"
fi
echo "defpdn regression: $([ $nfail = 0 ] && echo PASSED || echo "FAILED ($nfail)")"
exit $nfail
