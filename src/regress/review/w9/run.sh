#!/bin/bash
# w9 review regressions: database units other than 1000 per micron, alone and mixed in one run.
#    bash run.sh [path/to/MAGPARSER.exe]     (default ../../../MAGPARSER.exe)
# One PASS/FAIL line per test; exit status = number of failures.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXE="${1:-$HERE/../../../MAGPARSER.exe}"
[ -x "$EXE" ] || { echo "FAIL setup: no executable $EXE"; exit 1; }
EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/w9_review.XXXXXX")"; export PYTHONDONTWRITEBYTECODE=1
( cd "$WORK" && python3 "$HERE/gen_inputs.py" ) || { echo "FAIL setup: inputs"; exit 1; }
fails=0
report() { if [ "$2" = 0 ]; then echo "PASS $1"; else echo "FAIL $1 ${3:-}"; fails=$((fails+1)); fi; }
run() {      # run <log name> <ctr text>
    printf 'program w9\nvar temporary_layers memory\nvar temp_folder %s/\n%s\nend\n' "$WORK" "$2" > "$WORK/$1.ctr"
    ( cd "$WORK" && "$EXE" "$1.ctr" 64 > "$1.log" 2>&1 )
}
has() { /usr/bin/grep -aqE "$2" "$WORK/$1.log"; }
# areas <log> <units per micron>: the area of every layer of the deck in um2
areas() { python3 - "$WORK/$1.log" "$2" <<'PY'
import re, sys
n = float(sys.argv[2])
for l in open(sys.argv[1], errors="replace"):
    m = re.search(r"\b(m:\w+)\b.*area2?=\s*(\d+)", l)
    if m:
        print(m[1], "%.6f" % (int(m[2]) / n / n))
PY
}

# the same layout and deck in microns give the same areas, whatever the unit of the file
for mode in flat hier; do
    for u in 1000 2000 4000 10000; do
        ( cd "$WORK" && W9_FILE=u$u.gds "$EXE" "$HERE/deck.ctr" 64 --$mode > $mode$u.log 2>&1 ); rc=$?
        areas $mode$u $u > "$WORK/$mode$u.txt"
        [ $rc = 0 ] && [ "$(wc -l < "$WORK/$mode$u.txt")" = 11 ] && cmp -s "$WORK/flat1000.txt" "$WORK/$mode$u.txt"
        report ${mode}_$u $? "(rc=$rc, see $WORK/$mode$u.log)"
    done
done

# two designs with different units are the same shapes: nothing is left of their XOR
both() {     # both <name> <first> <second> [statement before them]
    run $1 "${4:-}
decl memory m = nothing
decl hierdesign a = $2
decl hierdesign b = $3
exec run m:x1 = a:L1_D0 ^ b:L1_D0
exec run m:x2 = a:L2_D0 ^ b:L2_D0
exec run m:x3 = a:L3_D0 ^ b:L3_D0
exec run m:s = b:L1_D0 SIZE nothing 0.05
exec run m:t = a:L1_D0 SIZE nothing 0.05
exec run m:x4 = m:s ^ m:t
exec area m:x1 m:x2 m:x3 m:x4 b:L1_D0"
    rc=$?
    [ $rc = 0 ] && [ "$(/usr/bin/grep -acE 'm:x[1-4] .*area2?= *0( |$)' "$WORK/$1.log")" = 4 ] &&
        ! has $1 'b:L1_D0 .*area2?= *0( |$)' && has $1 'converted from'
    report $1 $? "(rc=$rc, see $WORK/$1.log)"
}
both mixed_finer_first u4000.gds u1000.gds
both mixed_coarser_first u1000.gds u4000.gds
both mixed_not_a_multiple u4000.gds u10000.gds 'var precision 20000'
both var_precision_converts u1000.gds u1000.gds 'var precision 4000'
[ -z "$(ls "$WORK" | /usr/bin/grep '^units_')" ]; report copies_deleted $?

# a point off the grid of the run: refused, with the unit that would do
run off "decl design a = u1000.gds
decl design b = off4000.gds"
[ $? != 0 ] && has off 'put "var precision 4000" before the first design'; report off_grid_refused $? "(see $WORK/off.log)"
# distances used at 1000 units per micron, then another unit
run late "decl design a = u2000.gds
var precision 1000"
[ $? != 0 ] && has late 'before the first design'; report late_precision_refused $? "(see $WORK/late.log)"
run shapes "decl memory m = nothing
exec shapes m:s BOX 0 0 1 1
decl hierdesign a = u4000.gds
exec area m:s a:L2_D0"
[ $? = 0 ] && has shapes "converted from 4000 to 1000" && has shapes "m:s .*area2?= *[12]000000( |$)"; report shapes_before_design $? "(see $WORK/shapes.log)"
# a drawing takes the unit of the run: 0.002 x 0.001 mm = 2 um2
run dxf "decl hierdesign a = u4000.gds
decl design x = x.dxf
exec area x:L1_D0"
[ $? = 0 ] && has dxf 'area2?= *32000000( |$)'; report dxf_in_run_units $? "(see $WORK/dxf.log)"
if [ $fails = 0 ]; then rm -rf "$WORK"; echo "w9: 0 failure(s)"; else echo "w9: $fails failure(s); logs in $WORK"; fi
exit $fails
