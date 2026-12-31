#!/usr/bin/env bash
# Acceptance gate for algorithmic changes: RELATIONS.md stress regressions.
#   regress/stress/accept.sh [quick|full|rot400|large|all] [MAGPARSER.exe] [outdir]
# quick (minutes) must pass before every acceptance run; full + rot400 nightly; large weekly.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
TIER=${1:-quick}; EXE=${2:-$HERE/../../MAGPARSER.exe}; OUT=${3:-${TMPDIR:-/tmp}/stress_runs}
tiers=$TIER; [ "$TIER" = all ] && tiers="quick large full rot400"
rc=0; skipped=
for t in $tiers; do
  python3 "$HERE/stress_suite.py" run --tier "$t" --exe "$EXE" --out "$OUT" --keep-going || rc=1
  s=$(python3 -c 'import json,sys; print(" ".join(r["name"] for r in json.load(open(sys.argv[1])) if r["status"] == "SKIP"))' "$OUT/$t/summary.json") && skipped="$skipped $s"
done
skipped=$(echo $skipped)
[ $rc = 0 ] && echo "ACCEPT: stress tiers [$tiers] pass${skipped:+ (SKIPPED, not checked: $skipped)}" || echo "REJECT: stress tier failure (see $OUT/*/summary.json)"
exit $rc
