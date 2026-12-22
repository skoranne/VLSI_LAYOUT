#!/bin/bash
# w6 review regressions (result-layer state, box transforms, GRID, any-angle flush, hierarchical
# hook guards).    bash run.sh [path/to/MAGPARSER.exe]     (default ../../../MAGPARSER.exe)
# One PASS/FAIL line per test; exit status = number of failures.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXE="${1:-$HERE/../../../MAGPARSER.exe}"
[ -x "$EXE" ] || { echo "FAIL setup: no executable $EXE"; exit 1; }
EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/w6_review.XXXXXX")"
mkdir "$WORK/tmp"
( cd "$WORK" && python3 "$HERE/gen_inputs.py" ) || { echo "FAIL setup: inputs"; exit 1; }
fails=0
report() {   # report <name> <ok:0|1> [detail]
    if [ "$2" = 0 ]; then echo "PASS $1"; else echo "FAIL $1 ${3:-}"; fails=$((fails+1)); fi
}
run_ctr() {  # run_ctr <name>
    ( cd "$WORK" && "$EXE" "$HERE/$1.ctr" 64 > "$WORK/$1.log" 2>&1 )
}
has() { grep -aqE "$2" "$WORK/$1.log"; }

for t in stale_lhs transforms; do
    run_ctr $t; rc=$?; report $t $rc "(rc=$rc, see $WORK/$t.log)"
done

run_ctr grid; rc=$?
[ $rc = 0 ] && has grid 'm:g count=21$' && has grid 'm:f count=9$'; report grid_tiles $? "(rc=$rc)"

run_ctr anyangle_flush; rc=$?; report anyangle_flush $rc "(rc=$rc)"
run_ctr anyangle_flush_check; rc=$?; report anyangle_flush_roundtrip $rc "(rc=$rc)"

# abort_on_xor must also stop a run whose XOR took the hierarchical path
run_ctr hier_xor; rc=$?
[ $rc != 0 ] && has hier_xor 'hierarchical boolean applied' && has hier_xor 'abort_on_xor'
report hier_abort_on_xor $? "(rc=$rc)"

# an operation on a cell view covers that cell once, not the whole file
run_ctr cell_view; rc=$?
[ $rc = 0 ] && has cell_view 'm:x area= *500000( |$)'; report celldesign_scope $? "(rc=$rc)"

echo "w6: $fails failure(s); logs in $WORK"
exit $fails
