#!/usr/bin/env bash
# CTR operators checked against KLayout: EXTENTS (the bounding box of every polygon, KLayout
# `extents`) and SNAP gx [gy] (KLayout `snapped`).  XOR with the KLayout result must be empty.
# Usage: run_ctr_ops_regression.sh [MAGPARSER.exe] [workdir]   exit 0 = pass.  KLAYOUT: KLayout with Python.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=${1:-$HERE/../../MAGPARSER.exe}
WD=${2:-$(mktemp -d -t ctr_ops.XXXXXX)}
KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
echo "workdir: $WD"
fail=0
for seed in 1 2 3; do
  mkdir -p s$seed; cd s$seed || exit 2
  "$KL" -b -r "$HERE/gen_ops_input.py" -rd OUT=in.oas -rd SEED=$seed > gen.log 2>&1 || { echo "FAIL generator"; tail -3 gen.log; exit 2; }
  for mode in flat hierarchical; do
    cat > ops_$mode.ctr <<CTR
program ops
var temp_folder $WD/s$seed
var execution $mode
decl design d = in.oas
decl memory m = nothing
exec run m:ext = d:L1_D0 EXTENTS nothing
exec oasout m:ext ext.oas 10 0
exec run m:s35 = d:L1_D0 SNAP nothing 0.035
exec oasout m:s35 snap35.oas 11 0
exec run m:s25 = d:L1_D0 SNAPPED nothing 0.02 0.05
exec oasout m:s25 snap20x50.oas 12 0
end
CTR
    rm -f ext.oas snap35.oas snap20x50.oas
    if ! "$EXE" ops_$mode.ctr 16 > ops_$mode.log 2>&1; then echo "FAIL seed $seed $mode: MAGPARSER"; grep -E "ERROR|rror" ops_$mode.log | tail -3; fail=1; continue; fi
    if "$KL" -b -r "$HERE/chk_ops.py" -rd IN=in.oas > chk_$mode.log 2>&1; then echo "seed $seed $mode: $(tail -1 chk_$mode.log)"; else echo "FAIL seed $seed $mode"; cat chk_$mode.log | tail -5; fail=1; fi
  done
  cd ..
done
[ $fail -eq 0 ] && echo "CTR OPS REGRESSION PASSED" || echo "CTR OPS REGRESSION FAILED"
exit $fail
