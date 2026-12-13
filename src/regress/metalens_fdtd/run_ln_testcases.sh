#!/usr/bin/env bash
# Download LiNbO3 metalens/metasurface testcases and simulate with compact 4th-order FDTD.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
OUT="${LN_TEST_OUT:-/tmp/ln_testcases_run}"
TC="${LN_TESTCASES:-/tmp/ln_testcases_dl}"
mkdir -p "$OUT" "$TC"
echo "== LiNbO3 testcase download+simulate =="
LN_TESTCASES="$TC" LN_TEST_OUT="$OUT" "$JULIA" --startup-file=no "$HERE/simulate_ln_testcases.jl" > "$OUT/run.log" 2>&1
rc=$?
cat "$OUT/run.log" | tail -40
if [ $rc -eq 0 ] && grep -q "^PASS" "$OUT/run.log"; then
  echo "[PASS] ln_testcases report=$OUT/report.txt"
  exit 0
fi
echo "[FAIL] ln_testcases rc=$rc"
exit 1
