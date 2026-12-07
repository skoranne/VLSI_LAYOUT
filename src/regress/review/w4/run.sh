#!/usr/bin/env bash
# File   : run.sh
# Purpose: Review W4 (any-angle engine) regressions. One PASS/FAIL line per test; exit 0 = all pass.
#   run.sh [MAGPARSER.exe]        (default ../../../MAGPARSER.exe, i.e. src/MAGPARSER.exe)
# Unit executables are taken from the MAGPARSER directory when built there
# (make -f Makefile.nvf test_trapscan.exe test_trappred.exe test_trapmorph.exe test_traptopo.exe
#  test_replmemo.exe); a missing one is reported as SKIP. The CTR tests need klayout (batch mode)
# to write their OASIS inputs; without it they are SKIPped.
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

# ---------------------------------------------------------------- unit tests
# test_trapscan: self-intersection (nonzero rule), deterministic order over threads x bands,
#   corner-touching stripes / duplicate copies / tall banded edges scaling, window without seam
#   rejected, per-op stats, re-entrant sweep arenas
# test_trappred: IS_RECT_ROT / IS_SQ_ROT (octagons rejected, rotated rectangles 0..90 deg)
# test_trapmorph: micro-ear collar (SHRINK convex ear, GROW reflex notch)
# test_traptopo: piece_cover sweep = brute force; test_replmemo: bucketed ReplMemoize = all pairs
for t in test_trapscan test_trappred test_trapmorph test_traptopo test_replmemo; do
  if [ -x "$BIN/$t.exe" ]; then
    # time limit: master's shared sweep arenas hang the re-entrancy test
    if timeout "${W4_TIMEOUT:-1200}" "$BIN/$t.exe" > "$W/$t.log" 2>&1; then pass "$t"
    else fail "$t (rc=$?; log: $(grep -m3 FAIL "$W/$t.log" | tr '\n' ' '))"; fi
  else
    skip "$t (not built in $BIN)"
  fi
done

# ---------------------------------------------------------------- CTR tests
[ -x "$MP" ] || { fail "MAGPARSER not found: $MP"; echo "W4 failures: $fails"; exit "$fails"; }
if ! command -v klayout > /dev/null; then
  skip "selfint.ctr (klayout not found)"; skip "determinism.ctr (klayout not found)"
  echo "W4 failures: $fails"; exit "$fails"
fi
klayout -b -r "$HERE/gen_inputs.py" -rd out="$W" > "$W/gen.log" 2>&1 || { fail "gen_inputs.py"; exit "$fails"; }

# self-intersecting polygons: ASSERT_ZERO with abort level 2 -> non-zero exit on failure
sed -e "s#@WORK@#$W#g" "$HERE/selfint.ctr.in" > "$W/selfint.ctr"
if ( cd "$BIN" && "$MP" "$W/selfint.ctr" 64 ) > "$W/selfint.log" 2>&1 && ! grep -q "ASSERT_ZERO fail" "$W/selfint.log"; then
  pass "selfint.ctr (bow-ties, pentagram, figure-eight, bow-tie operand)"
else
  fail "selfint.ctr ($(grep -m1 -E 'ASSERT_ZERO fail|ERROR' "$W/selfint.log"))"
fi

# determinism: identical OASIS bytes for every thread / band count
ref=""
for cfg in "1 0" "4 0" "13 0" "8 7" "20 64"; do
  set -- $cfg
  tag="t$1_b$2"
  sed -e "s#@WORK@#$W#g" -e "s#@OUT@#$W/$tag#g" "$HERE/determinism.ctr.in" > "$W/$tag.ctr"
  if ! ( cd "$BIN" && OMP_NUM_THREADS=$1 MAGPARSER_BAND_SWEEP_BANDS=$2 "$MP" "$W/$tag.ctr" 64 ) > "$W/$tag.log" 2>&1; then
    fail "determinism.ctr run $tag"; continue
  fi
  if [ -z "$ref" ]; then ref=$tag; continue; fi
  same=1
  for r in o x n; do cmp -s "$W/${ref}_$r.oas" "$W/${tag}_$r.oas" || same=0; done
  if [ $same = 1 ]; then pass "determinism.ctr $tag = $ref (OASIS bytes)"; else fail "determinism.ctr $tag != $ref (OASIS bytes)"; fi
done

echo "W4 failures: $fails"
exit "$fails"
