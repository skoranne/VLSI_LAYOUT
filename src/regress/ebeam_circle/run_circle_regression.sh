#!/usr/bin/env bash
# Circular-shot fracturing regression (CircleRule / CircleOpt, Zhang et al. DAC'24); docs: docs/ebeam/README.md.
# Usage: run_circle_regression.sh [--out DIR] [--quick] [--mutations] [--legacy-bin OLD_db_multibeam_writer]
#   default      unit tests + golden regression (5 targets, MC verification, C++ writer cross-check)
#                + gdstk read-back of the CIRCLE OASIS files when a Python with gdstk is available
#   --quick      golden regression on disc,sraf only, no MC
#   --mutations  also run mutations.jl (every deliberate bug must be caught by the unit tests)
#   --legacy-bin also check that db_multibeam_writer's default mode is byte-identical to OLD
# Env: JULIA (julia), THREADS (5), WRITER (src/db/db_multibeam_writer), GDSTK_PYTHON.
# Exit status = number of failed stages.
set -u
HERE=$(cd "$(dirname "$0")" && pwd); DB=$(cd "$HERE/../../db" && pwd)
JULIA=${JULIA:-julia}; THREADS=${THREADS:-5}; WRITER=${WRITER:-$DB/db_multibeam_writer}
PY=${GDSTK_PYTHON:-/Users/skoranne/opt/anaconda3/bin/python3}
OUT=/tmp/circlefrac_regress; QUICK=0; MUT=0; LEGACY=""
while [ $# -gt 0 ]; do
  case "$1" in
    --out) OUT=$2; shift ;;
    --quick) QUICK=1 ;;
    --mutations) MUT=1 ;;
    --legacy-bin) LEGACY=$2; shift ;;
    *) echo "unknown argument $1"; exit 2 ;;
  esac; shift
done
mkdir -p "$OUT"; fails=0
stage() {
  local name=$1; shift
  echo "== $name =="
  "$@" > "$OUT/$name.log" 2>&1; local rc=$?
  if [ $rc -eq 0 ]; then echo "[PASS] $name"; else echo "[FAIL] $name (rc=$rc, log $OUT/$name.log)"; tail -15 "$OUT/$name.log" | sed 's/^/  /'; fails=$((fails+1)); fi
}
stage unit_tests "$JULIA" --startup-file=no "$HERE/test_circlefrac.jl"
W=(); [ -x "$WRITER" ] && W=(--writer "$WRITER") || echo "note: $WRITER not built; skipping the C++ cross-check"
if [ $QUICK = 1 ]; then
  stage golden "$JULIA" --startup-file=no -t "$THREADS" "$HERE/regress_circlefrac.jl" --out "$OUT/golden" --only disc,sraf --no-mc "${W[@]}"
else
  stage golden "$JULIA" --startup-file=no -t "$THREADS" "$HERE/regress_circlefrac.jl" --out "$OUT/golden" "${W[@]}"
fi
grep -E "^\| |^### |checks passed" "$OUT/golden.log" | grep -E "### |CircleRule \||CircleOpt \||rect \(VSB\)|checks passed" | head -40
if [ ${#W[@]} -gt 0 ] && "$PY" -c "import gdstk" 2>/dev/null; then
  stage oasis_gdstk "$PY" "$HERE/check_oasis_gdstk.py" "$OUT/golden"
fi
[ $MUT = 1 ] && stage mutations "$JULIA" --startup-file=no "$HERE/mutations.jl" --jobs 6 && grep -E "KILLED|SURVIVED|mutations:" "$OUT/mutations.log"
[ -n "$LEGACY" ] && stage legacy_identity "$HERE/legacy/check_legacy_identity.sh" "$LEGACY" "$WRITER" "$OUT/legacy"
echo "== circle regression: $fails failed stage(s) ($OUT) =="
exit $fails
