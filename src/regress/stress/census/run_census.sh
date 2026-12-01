#!/usr/bin/env bash
# Replicated-array census regression (plan D2/D4): TRAPCENSUS on a rotated ARRAY without
# flattening it.
#  1. a small array runs with band height m1; the census must equal the flattened array's
#     one-pass seam result exactly (areas + seam-cut digests, FLATCHECK);
#  2. the same array with band height m2, run in two halves (-bands, as the cluster splits it)
#     with a resume: the census lines must be identical to run 1 (band-plan invariance).
#   run_census.sh [TRAPCENSUS.exe] [workdir]
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=$(readlink -f "${1:-$HERE/../../../TRAPCENSUS.exe}"); W=${2:-${TMPDIR:-/tmp}/census}; mkdir -p "$W"
D=${STRESS_DESIGNS:-/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS}
LIB=${CENSUS_LIB:-$D/SMALL_SDT/SMALL_SDT_C.oas}
fail=0
for ang in 15 30; do
  tag=sdt2x2_r$ang
  rm -f "$W/$tag"_*.jsonl
  "$EXE" "$LIB" - 2 2 500 $ang 65/20 66/20 -G 4096 -m 3 -o "$W/${tag}_m3.jsonl" -flat "$W/${tag}.oas" -tmp "$W" \
      > "$W/${tag}_m3.log" 2>&1 || { echo "FAIL $tag run 1 (rc $?)"; fail=$((fail+1)); }
  grep -q '^FLATCHECK PASS' "$W/${tag}_m3.log" || { echo "FAIL $tag FLATCHECK"; grep '^FLATCHECK' "$W/${tag}_m3.log"; fail=$((fail+1)); }
  "$EXE" "$LIB" - 2 2 500 $ang 65/20 66/20 -G 4096 -m 7 -o "$W/${tag}_m7.jsonl" -bands 0:40 -tmp "$W" > /dev/null 2>&1
  "$EXE" "$LIB" - 2 2 500 $ang 65/20 66/20 -G 4096 -m 7 -o "$W/${tag}_m7.jsonl" -tmp "$W" > "$W/${tag}_m7.log" 2>&1 \
      || { echo "FAIL $tag run 2"; fail=$((fail+1)); }
  # n differs with the band plan (trapezoids are cut at band rows); areas and digests do not
  a=$(grep '^CENSUS op=' "$W/${tag}_m3.log" | sed 's/ n=[0-9]*//'); b=$(grep '^CENSUS op=' "$W/${tag}_m7.log" | sed 's/ n=[0-9]*//')
  if [ -n "$a" ] && [ "$a" = "$b" ]; then echo "PASS $tag census band-plan invariant + FLATCHECK"
  else echo "FAIL $tag census differs between band plans"; fail=$((fail+1)); fi
  grep -q 'CENSUS identities PASS' "$W/${tag}_m7.log" || { echo "FAIL $tag identities"; fail=$((fail+1)); }
done
# 3. memo mode (exact replication of disjoint instances): 1x1 memo == 1x1 banded, and the
#    patterns sweep (AND, NOT, BNOTA; others derived) == the full 7-op sweep, on a 2x2 memo run
tag=sdt_memo; rm -f "$W/$tag"_*.jsonl
cen() { "$EXE" "$LIB" - "$@" -G 4096 -m 3 -tmp "$W" | grep '^CENSUS op=' | sed 's/ n=[0-9]*//'; }
a=$(cen 1 1 500 15 65/20 66/20 -o "$W/${tag}_b1.jsonl"); b=$(cen 1 1 500 15 65/20 66/20 -o "$W/${tag}_m1.jsonl" -memo)
if [ -n "$a" ] && [ "$a" = "$b" ]; then echo "PASS memo 1x1 == banded 1x1"; else echo "FAIL memo 1x1 != banded 1x1"; fail=$((fail+1)); fi
a=$(cen 2 2 500 15 65/20 66/20 -o "$W/${tag}_m4.jsonl" -memo | grep -oE 'op=[A-Z]+|a2hi=[0-9-]+ a2lo=[0-9]+' | paste -sd' ')
b=$(cen 2 2 500 15 65/20 66/20 -o "$W/${tag}_m4p.jsonl" -memo -patterns | grep -oE 'op=[A-Z]+|a2hi=[0-9-]+ a2lo=[0-9]+' | paste -sd' ')
if [ -n "$a" ] && [ "$a" = "$b" ]; then echo "PASS patterns == full (memo 2x2)"; else echo "FAIL patterns != full"; fail=$((fail+1)); fi
echo "== census: $fail failure(s) =="
[ $fail = 0 ]
