#!/usr/bin/env bash
# db_multibeam_writer regression: exact polygon input (any-angle, flattened arrays, layer filter),
# PEC convergence + pass flag, KLayout check that the written shots cover the layer exactly.
# tiled_check.py: tiled=1 (dose range, fog, correction mode, shots CSV; needs numpy and scipy).
# Usage: run_multibeam_regression.sh [workdir]   exit 0 = pass
set -u
HERE=$(cd "$(dirname "$0")" && pwd); DB=$(cd "$HERE/../.." && pwd)
WD=${1:-$(mktemp -d -t mbw.XXXXXX)}; KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
fail=0
"$KL" -b -r "$HERE/mk_mbw_case.py" -rd out="$WD/t.oas" || exit 2
"$DB/db_multibeam_writer" t.oas o.oas > nolayer.log 2>&1; rc=$?
[ $rc = 2 ] || { echo "FAIL: multi-layer input without layer= must be rejected (rc=$rc)"; fail=1; }
"$DB/db_multibeam_writer" t.oas o.oas layer=10/0 pixel_nm=20 passes=8 | tee mbw.log || { echo "FAIL: writer rc=$?"; fail=1; }
grep -q 'pass=true' o.oas.report.txt || { echo "FAIL: report pass=false"; fail=1; }
"$KL" -b -r "$HERE/mbw_check.py" -rd inp=t.oas -rd shots=o.oas -rd px=20 | tee chk.log
grep -q ' OK$' chk.log || fail=1
"$DB/db_multibeam_writer" t.oas o1.oas layer=10/0 pixel_nm=20 passes=1 > dwell.log 2>&1
[ $? = 1 ] && grep -q 'pass=false' o1.oas.report.txt || { echo "FAIL: dwell over limit must fail"; fail=1; }
python3 "$HERE/tiled_check.py" "$DB/db_multibeam_writer" "$WD/tiled" || { echo "FAIL: tiled=1"; fail=1; }
[ $fail = 0 ] && echo "PASS multibeam ($WD)" || echo "FAIL multibeam ($WD)"
exit $fail
