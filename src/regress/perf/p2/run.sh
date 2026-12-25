#!/usr/bin/env bash
# File   : run.sh
# Purpose: P2 regressions (compact trapezoid storage, exact banded any-angle Booleans).
#   run.sh [MAGPARSER.exe]        (default ../../../MAGPARSER.exe, i.e. src/MAGPARSER.exe)
# One PASS/FAIL line per test; exit status = number of failures.
#   1. test_compact_trap.exe (if built next to MAGPARSER) at 1 and 20 threads: encode/pack/decode
#      round trip, window decode, canonical order.
#   2. bandeq.ctr on rotated arrays (gen_rot.py via klayout) at 30 and 45 degrees, with long
#      wires (snap-rounding closure across many bands) and two band sizes: banded OR / AND / NOT /
#      XOR == one pass (ASSERT_ZERO on the XOR of the two, AABANDCHECK record for record,
#      identical LAYER_DIGEST traps/hsum and MEASURE polygons/holes/vertices/area).
#   3. cold forms: the same CTR with every idle trapezoid layer forced cold as CompactTrap
#      (MAGPARSER_AA_COMPACT=1, tiny budget) gives the same digests as the zstd cold form.
# Needs klayout (batch mode) for the inputs; without it the CTR tests are SKIPped.
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
MP="$(realpath "${1:-$HERE/../../../MAGPARSER.exe}")"
BIN="$(dirname "$MP")"
fails=0
pass() { echo "PASS $1"; }
fail() { echo "FAIL $1"; fails=$((fails + 1)); }
skip() { echo "SKIP $1"; }
W="$(mktemp -d)"
trap 'rm -rf -- "${W:?}"' EXIT

if [ -x "$BIN/test_compact_trap.exe" ]; then
  for th in 1 20; do
    if OMP_NUM_THREADS=$th timeout 1200 "$BIN/test_compact_trap.exe" > "$W/tct$th.log" 2>&1; then
      pass "test_compact_trap (OMP_NUM_THREADS=$th)"
    else
      fail "test_compact_trap (OMP_NUM_THREADS=$th): $(grep -m3 FAIL "$W/tct$th.log" | tr '\n' ' ')"
    fi
  done
else
  skip "test_compact_trap (not built in $BIN)"
fi

[ -x "$MP" ] || { fail "MAGPARSER not found: $MP"; echo "P2 failures: $fails"; exit "$fails"; }
if ! command -v klayout > /dev/null; then
  skip "bandeq.ctr (klayout not found)"; echo "P2 failures: $fails"; exit "$fails"
fi

# digest / measure lines of layer pairs X1, X2 must agree (layer name and line number stripped)
same_pair() {   # log a b
  local log=$1 a=$2 b=$3 da db ma mb
  da=$(grep -E "^LAYER_DIGEST .* layer=m:MTL_$a " "$log" | sed -e 's/.* traps=/traps=/')
  db=$(grep -E "^LAYER_DIGEST .* layer=m:MTL_$b " "$log" | sed -e 's/.* traps=/traps=/')
  ma=$(grep -E "^MEASURE .* layer=m:$a " "$log" | sed -e 's/.* boxes=/boxes=/' -e 's/ time=.*//')
  mb=$(grep -E "^MEASURE .* layer=m:$b " "$log" | sed -e 's/.* boxes=/boxes=/' -e 's/ time=.*//')
  [ -n "$da" ] && [ "$da" = "$db" ] && [ -n "$ma" ] && [ "$ma" = "$mb" ]
}

for angle in 30 45; do
  klayout -b -r "$HERE/gen_rot.py" -rd out="$W" -rd angle=$angle -rd n=${P2_N:-16} > "$W/gen$angle.log" 2>&1 \
    || { fail "gen_rot.py angle=$angle"; continue; }
  for band in 2000 9000; do
    tag="r${angle}_b$band"
    sed -e "s#@WORK@#$W#g" -e "s#@DESIGN@#$W/rot_$angle.oas#g" -e "s#@BAND@#$band#g" \
        "$HERE/bandeq.ctr.in" > "$W/$tag.ctr"
    if ! ( cd "$BIN" && MAGPARSER_AA_BAND_CHECK=1 MAGPARSER_LAYER_DIGEST=1 MAGPARSER_AA_PROFILE=1 \
           timeout "${P2_TIMEOUT:-1800}" "$MP" "$W/$tag.ctr" 64 ) > "$W/$tag.log" 2>&1; then
      fail "bandeq $tag run (rc=$?; $(grep -m2 -E 'ASSERT_ZERO|ERROR|FAIL' "$W/$tag.log" | tr '\n' ' '))"; continue
    fi
    nb=$(grep -o 'bands=[0-9]*' "$W/$tag.log" | grep -m1 -o '[0-9]*')
    npass=$(grep -c '^AABANDCHECK PASS' "$W/$tag.log"); nfail=$(grep -c 'AABANDCHECK FAIL' "$W/$tag.log")
    bad=""
    for p in o a n x; do same_pair "$W/$tag.log" ${p}1 ${p}2 || bad="$bad $p"; done
    if [ "$npass" = 4 ] && [ "$nfail" = 0 ] && [ -z "$bad" ] && ! grep -q 'ASSERT_ZERO fail' "$W/$tag.log" \
       && [ "${nb:-0}" -gt 1 ]; then
      pass "bandeq $tag ($nb bands: OR/AND/NOT/XOR identical, digests, PNUM measures)"
    else
      fail "bandeq $tag (bands=$nb checks pass=$npass fail=$nfail differing:$bad)"
    fi
  done
  # cold forms: zstd vs CompactTrap (layers of >= 65536 trapezoids go cold: a 40 x 40 array)
  tag="r${angle}_cold"
  klayout -b -r "$HERE/gen_rot.py" -rd out="$W" -rd angle=$angle -rd n=40 -rd long=0 > "$W/genc$angle.log" 2>&1 \
    || { fail "gen_rot.py angle=$angle long=0"; continue; }
  sed -e "s#@WORK@#$W#g" -e "s#@DESIGN@#$W/rot_${angle}_short.oas#g" -e "s#@BAND@#0#g" "$HERE/bandeq.ctr.in" > "$W/$tag.ctr"
  ok=1
  for f in 0 1; do
    ( cd "$BIN" && MAGPARSER_AA_COMPACT=$f MAGPARSER_COMPACT_BUDGET_GB=0.000001 MAGPARSER_LAYER_DIGEST=1 \
      MAGPARSER_PHASE_TIMERS=1 timeout "${P2_TIMEOUT:-1800}" "$MP" "$W/$tag.ctr" 64 ) > "$W/${tag}_$f.log" 2>&1 || ok=0
    grep -E '^(LAYER_DIGEST|MEASURE)' "$W/${tag}_$f.log" | sed -e 's/ time=.*//' > "$W/${tag}_$f.sum"
  done
  ncomp=$(grep -c 'trapezoid layer cold (compact)' "$W/${tag}_1.log")
  if [ $ok = 1 ] && [ -s "$W/${tag}_0.sum" ] && cmp -s "$W/${tag}_0.sum" "$W/${tag}_1.sum" && [ "$ncomp" -gt 0 ]; then
    pass "cold forms $tag (CompactTrap x$ncomp == zstd: digests and measures)"
  else
    fail "cold forms $tag (rc ok=$ok, compact layers=$ncomp)"
  fi
done

echo "P2 failures: $fails"
exit "$fails"
