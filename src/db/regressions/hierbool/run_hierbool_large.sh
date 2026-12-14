#!/usr/bin/env bash
# Large/complex hierarchical boolean regression.
# Primary proof: db_hierbool self-checks XOR(flattened_result, flattened_reference)==0 and exits 0.
# Secondary: independent KLayout XOR check on selected cases.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
BIN="$ROOT/src/db/db_hierbool"
KLAYOUT="${KLAYOUT:-/usr/bin/klayout}"
TMP="${TMPDIR:-/tmp}/hierbool_large_$$"
mkdir -p "$TMP"
pass=0; fail=0

run_case() {
  local name="$1"; shift
  local out="$TMP/${name}.oas"
  echo "== $name =="
  if /usr/bin/time -p "$BIN" "$@" "$out" >"$TMP/${name}.log" 2>&1; then
    echo "  PASS $(tail -1 "$TMP/${name}.log")"
    pass=$((pass+1))
  else
    rc=$?
    echo "  FAIL rc=$rc $(tail -2 "$TMP/${name}.log" | tr '\n' ' ')"
    fail=$((fail+1))
  fi
}

SB=/scratch1/skoranne/LARGE_DESIGNS/NV_NVDLA_top_out/subblocks_gds
CMAC="$SB/cmac_int8_tile_top.gds"

# Real hierarchical GDS (Sky130 NVDLA subblock). Rectilinear layers selected.
run_case cmac64_and    "$CMAC" "$TMP/cmac64_and.oas"   AND    64:20 64:16 200:0
run_case cmac64_or     "$CMAC" "$TMP/cmac64_or.oas"    OR     64:20 64:16 201:0
run_case cmac64_not    "$CMAC" "$TMP/cmac64_not.oas"   NOT    64:20 64:16 202:0
run_case cmac64_xor    "$CMAC" "$TMP/cmac64_xor.oas"   XOR    64:20 64:16 203:0
run_case cmac64_grow   "$CMAC" "$TMP/cmac64_grow.oas"  GROW   64:20 64:20 204:0 50
run_case cmac64_shrink "$CMAC" "$TMP/cmac64_shrink.oas" SHRINK 64:20 64:20 205:0 50
run_case cmac64_size   "$CMAC" "$TMP/cmac64_size.oas"  SIZE   64:20 64:20 206:0 50
run_case cmac64_merge  "$CMAC" "$TMP/cmac64_merge.oas" MERGE  64:20 64:20 207:0

# Independent KLayout XOR check (cmac AND)
echo "== KLayout independent check: cmac64_and =="
cat > "$TMP/klcheck.rb" << 'RB'
lyA=RBA::Layout.new; lyA.read($inp)
la=lyA.layer(64,20); lb=lyA.layer(64,16)
ref=RBA::Region.new(lyA.top_cell.begin_shapes_rec(la)) & RBA::Region.new(lyA.top_cell.begin_shapes_rec(lb))
lyO=RBA::Layout.new; lyO.read($out)
ro=RBA::Region.new(lyO.top_cell.begin_shapes_rec(lyO.layer(200,0)))
puts "xor=#{(ref^ro).area} ref=#{ref.area} out=#{ro.area} out_cells=#{lyO.cells}"
RB
if [ -x "$KLAYOUT" ]; then
  kres=$("$KLAYOUT" -b -r "$TMP/klcheck.rb" -rd inp="$CMAC" -rd out="$TMP/cmac64_and.oas" 2>&1 | tail -1)
  echo "  $kres"
  echo "$kres" | grep -q 'xor=0' && echo "  KLAYOUT_PASS" || { echo "  KLAYOUT_FAIL"; fail=$((fail+1)); }
fi

echo "== SUMMARY pass=$pass fail=$fail =="
[ "$fail" -eq 0 ]
