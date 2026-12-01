#!/usr/bin/env bash
# L4 scale run (plan "Scale runs"): MW4x4 ARRAY 16x16 (GAP 20000) at 15 and 30 degrees, layers
# 65/20 x 66/20, about 3e11 flat trapezoids. Memo mode (exact replication of the disjoint
# instances, instance-relative seams) + patterns sweep (AND, NOT, BNOTA; OR/XOR/A/B areas derived).
# Resumable: rerunning skips the bands already in the jsonl checkpoint. Runs under memwatch.
#   run_l4.sh [workdir] [MW4x4.oas]
# Reference results (2026-12-01): db/regressions/README.md (identities PASS, 2.66e11 swept
# trapezoids per angle, 37 / 57 min, peak RSS 12-13 GB on the GB10).
HERE=$(cd "$(dirname "$0")" && pwd)
E=$(readlink -f "$HERE/../../../TRAPCENSUS.exe")
MW=$HERE/../memwatch.py
W=${1:-/scratch1/skoranne/STRESS_CENSUS}; IN=${2:-${STRESS_MW4X4:-/home/skoranne/MW4x4.oas}}
mkdir -p "$W" && cd "$W" || exit 2
for ang in 15 30; do
  python3 "$MW" --rss-gb 60 -- "$E" "$IN" - 16 16 20000 $ang 65/20 66/20 -G 65536 -m 1 \
      -memo -patterns -o mw4x4_a16_r0${ang}.jsonl -tmp . > mw4x4_a16_r0${ang}.log 2>&1
  grep -E '^CENSUS (op=|identities)' mw4x4_a16_r0${ang}.log
done
