#!/usr/bin/env bash
# Acceptance gate for algorithmic changes: RELATIONS.md stress regressions.
#   regress/stress/accept.sh [quick|full|rot400|large|all] [MAGPARSER.exe] [outdir]
# quick (minutes) must pass before every acceptance run; full + rot400 nightly; large weekly.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
TIER=${1:-quick}; EXE=${2:-$HERE/../../MAGPARSER.exe}; OUT=${3:-${TMPDIR:-/tmp}/stress_runs}
tiers=$TIER; [ "$TIER" = all ] && tiers="quick large full rot400"
rc=0
for t in $tiers; do
  python3 "$HERE/stress_suite.py" run --tier "$t" --exe "$EXE" --out "$OUT" --keep-going || rc=1
done
[ $rc = 0 ] && echo "ACCEPT: stress tiers [$tiers] pass" || echo "REJECT: stress tier failure (see $OUT/*/summary.json)"
exit $rc
