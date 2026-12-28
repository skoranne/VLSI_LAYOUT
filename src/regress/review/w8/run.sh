#!/bin/bash
# w8 review regression: `exec oasout` after the layer of a hierarchical result was deleted or
# drawn anew must write what the layer holds, not the cells kept from the operation.
#     bash run.sh [path/to/MAGPARSER.exe]     (default ../../../MAGPARSER.exe)
# One PASS/FAIL line per test; exit status = number of failures.
# (test_gpu_curvilinear_anyangle, db/test_gpu_flat_fault: the GPU items of the same review)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXE="${1:-$HERE/../../../MAGPARSER.exe}"
[ -x "$EXE" ] || { echo "FAIL setup: no executable $EXE"; exit 1; }
EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/w8_review.XXXXXX")"
export PYTHONDONTWRITEBYTECODE=1
python3 "$HERE/oas_tool.py" write "$WORK/h.oas" || { echo "FAIL setup: input"; exit 1; }
fails=0
t() {        # t <name> <cells of the file> <statement after the operation> [operator]
    printf '%s\n' 'program w8' 'var temporary_layers memory' 'decl hierdesign d = h.oas' 'decl memory m = nothing' \
        "exec run m:x = d:L1_D0 ${4:-*} d:L2_D0" "$3" "exec oasout m:x $1.oas 7 0" 'end' > "$WORK/$1.ctr"
    ( cd "$WORK" && "$EXE" "$1.ctr" 64 > "$1.log" 2>&1 )
    local rc=$? n
    n="$(python3 "$HERE/oas_tool.py" cells "$WORK/$1.oas" 2>&1 | tail -1)"
    if [ $rc = 0 ] && /usr/bin/grep -aq 'hierarchical boolean applied' "$WORK/$1.log" && [ "$n" = "$2" ]; then echo "PASS $1"
    else echo "FAIL $1 (rc=$rc, '$n', should be '$2'; see $WORK/$1.log)"; fails=$((fails+1)); fi
}
t kept      'kept cells'     'info'
t union     'kept cells'     'info' +
t deleted   'no kept cells'  'delete m:x'
t redrawn   'no kept cells'  'exec shapes m:x BOX 0 0 1 2'
[ $fails = 0 ] && rm -rf "$WORK"
exit $fails
