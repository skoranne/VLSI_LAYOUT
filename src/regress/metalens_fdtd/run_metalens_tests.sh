#!/usr/bin/env bash
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
JULIA="${JULIA:-$HOME/.juliaup/bin/julia}"
OUT="${OUT:-/tmp/metalens_tests}"
mkdir -p "$OUT"
fails=0
echo "== metalens design/analysis spec tests =="
"$JULIA" --startup-file=no "$HERE/test_metalens_design.jl" > "$OUT/spec_tests.log" 2>&1
rc=$?
cat "$OUT/spec_tests.log"
[ $rc -eq 0 ] || fails=$((fails+1))
echo "== LiNbO3 compact FDTD =="
MASK_BOXES="" LN_FDTD_OUT="$OUT/fdtd" "$JULIA" --startup-file=no "$HERE/ln_fdtd_compact.jl" > "$OUT/fdtd.log" 2>&1
rc=$?
tail -5 "$OUT/fdtd.log"
[ $rc -eq 0 ] || fails=$((fails+1))
echo "== metalens tests: $fails failure(s) =="
exit $fails
