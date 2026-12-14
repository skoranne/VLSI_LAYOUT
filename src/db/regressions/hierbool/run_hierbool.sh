#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
DB="$ROOT/src/db"
BIN="$DB/db_hierbool"
KLAYOUT="${KLAYOUT:-/usr/bin/klayout}"
TMP="$(mktemp -d /tmp/hierbool.XXXXXX)"
trap 'rm -rf "$TMP"' EXIT

make -C "$DB" -j4 db_hierbool >/dev/null

cat > "$TMP/mk.rb" <<'RB'
ly = RBA::Layout.new
ly.dbu = 0.001
top = ly.create_cell("TOP")
leaf = ly.create_cell("LEAF")
l1 = ly.layer(1,0); l2 = ly.layer(2,0)
leaf.shapes(l1).insert(RBA::Box.new(0,0,1000,1000))
leaf.shapes(l2).insert(RBA::Box.new(0,0,1000,1000))
top.insert(RBA::CellInstArray.new(leaf.cell_index, RBA::Trans.new(0,0)))
top.insert(RBA::CellInstArray.new(leaf.cell_index, RBA::Trans.new(5000,0)))
ly.write($inp)
RB
"$KLAYOUT" -b -r "$TMP/mk.rb" -rd inp="$TMP/in.oas" >/dev/null 2>&1

for op in AND OR NOT XOR; do
  "$BIN" "$TMP/in.oas" "$TMP/out_${op}.oas" "$op" 1:0 2:0 10:0 > "$TMP/${op}.log"
  cat > "$TMP/check.rb" <<'RB'
lyA=RBA::Layout.new; lyA.read($inp)
la=lyA.layer(1,0); lb=lyA.layer(2,0)
ra=RBA::Region.new(lyA.top_cell.begin_shapes_rec(la))
rb=RBA::Region.new(lyA.top_cell.begin_shapes_rec(lb))
ref = case $op
when 'AND' then ra & rb
when 'OR' then ra | rb
when 'NOT' then ra - rb
when 'XOR' then ra ^ rb
end
lyO=RBA::Layout.new; lyO.read($out)
ro=RBA::Region.new(lyO.top_cell.begin_shapes_rec(lyO.layer(10,0)))
puts "xor=#{(ref^ro).area} ref=#{ref.area} out=#{ro.area} cells=#{lyO.cells}"
RB
  sed "s/\$op/'$op'/" "$TMP/check.rb" > "$TMP/check2.rb"
  res=$("$KLAYOUT" -b -r "$TMP/check2.rb" -rd inp="$TMP/in.oas" -rd out="$TMP/out_${op}.oas" 2>&1 | tail -1)
  echo "$op $res"
  echo "$res" | grep -q 'xor=0' || { echo "FAIL $op"; exit 1; }
done

for op in GROW SHRINK SIZE; do
  "$BIN" "$TMP/in.oas" "$TMP/out_${op}.oas" "$op" 1:0 1:0 10:0 100 > "$TMP/${op}.log"
  cat > "$TMP/checku.rb" <<'RB'
lyA=RBA::Layout.new; lyA.read($inp)
ra=RBA::Region.new(lyA.top_cell.begin_shapes_rec(lyA.layer(1,0)))
ref = case $op
when 'GROW' then ra.sized(100)
when 'SHRINK' then ra.sized(-100)
when 'SIZE' then ra.sized(100)
end
lyO=RBA::Layout.new; lyO.read($out)
ro=RBA::Region.new(lyO.top_cell.begin_shapes_rec(lyO.layer(10,0)))
puts "xor=#{(ref^ro).area} ref=#{ref.area} out=#{ro.area} cells=#{lyO.cells}"
RB
  sed "s/\$op/'$op'/" "$TMP/checku.rb" > "$TMP/checku2.rb"
  res=$("$KLAYOUT" -b -r "$TMP/checku2.rb" -rd inp="$TMP/in.oas" -rd out="$TMP/out_${op}.oas" 2>&1 | tail -1)
  echo "$op $res"
  echo "$res" | grep -q 'xor=0' || { echo "FAIL $op"; exit 1; }
done
echo "OK"
