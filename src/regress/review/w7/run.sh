#!/bin/bash
# w7 review regressions: database units, exit status of failed loads and commands, streaming of
# interleaved layers.    bash run.sh [path/to/MAGPARSER.exe]     (default ../../../MAGPARSER.exe)
# One PASS/FAIL line per test; exit status = number of failures.
# (test_crowded, test_edge_select: `make check-unit`)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXE="${1:-$HERE/../../../MAGPARSER.exe}"
[ -x "$EXE" ] || { echo "FAIL setup: no executable $EXE"; exit 1; }
EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/w7_review.XXXXXX")"
( cd "$WORK" && PYTHONDONTWRITEBYTECODE=1 python3 "$HERE/gen_inputs.py" ) || { echo "FAIL setup: inputs"; exit 1; }
fails=0; export PYTHONDONTWRITEBYTECODE=1
report() {   # report <name> <ok:0|1> [detail]
    if [ "$2" = 0 ]; then echo "PASS $1"; else echo "FAIL $1 ${3:-}"; fails=$((fails+1)); fi
}
run() {      # run <log name> <ctr text>
    printf '%s\n' "$2" > "$WORK/$1.ctr"
    ( cd "$WORK" && "$EXE" "$1.ctr" 64 > "$1.log" 2>&1 )
}
has() { /usr/bin/grep -aqE "$2" "$WORK/$1.log"; }
HEAD=$'program w7\nvar temporary_layers memory'

# 0.5 um around a box of 1 um is a box of 2 um, whatever the database unit
for u in 1000 2000; do
    ( cd "$WORK" && W7_GDS=u$u.gds "$EXE" "$HERE/units.ctr" 64 > units$u.log 2>&1 ); rc=$?
    [ $rc = 0 ] && has units$u "m:s .*[ =]$((2 * 4 * u * u))( |\$)" && has units$u 'm:n count=1$'
    report units_$u $? "(rc=$rc, see $WORK/units$u.log)"
done
run units_out "$HEAD
decl design d = u2000.gds
decl memory m = nothing
exec run m:s = d:L1_D0 SIZE nothing 0.5
exec oasout m out.oas [
  s=1:0
]
end"; rc=$?
[ $rc = 0 ] && python3 - "$WORK/out.oas" <<'PY'
import sys
d = open(sys.argv[1], "rb").read()
i = d.index(b"%SEMI-OASIS\r\n") + 13
assert d[i] == 1 and d[i + 1:i + 5] == b"\x031.0"
assert d[i + 5] == 0                       # unit: a positive whole number
v = s = 0
for b in d[i + 6:]:
    v |= (b & 127) << s; s += 7
    if b < 128:
        break
assert v == 2000, v
PY
report units_in_oasis_output $? "(rc=$rc, see $WORK/units_out.log)"
run mixed "$HEAD
decl design a = u1000.gds
decl design b = u2000.gds
end" && has mixed 'converted from 2000 to 1000'; report units_mixed_converted $?
run mixed_ok "$HEAD
var precision 2000
decl design a = u1000.gds
decl design b = u2000.gds
end" && has mixed_ok 'converted from 1000 to 2000'; report units_var_precision_converts $?
run ubad "$HEAD
decl design a = ubad.gds
end"; [ $? != 0 ]; report units_fraction_refused $?

L2D="$(dirname "$EXE")/db/db_oasis2lefdef"       # DEF export labels its coordinates with the file's unit
if [ -x "$L2D" ]; then
    ( cd "$WORK" && "$L2D" u2000.gds u.lef u.def --connect M1 --map M1=1:0:ROUTING > l2d.log 2>&1 &&
      /usr/bin/grep -q '^UNITS DISTANCE MICRONS 2000 ;' u.def )
    report units_in_def_export $?
fi

for f in missing.gds missing.oas missing.mag trunc.gds; do
    run load_$f "$HEAD
decl design a = $f
end"; [ $? != 0 ]; report load_failure_$f $?
done
run lib "$HEAD
decl hierdesign a = missing.gds u1000.gds
end"; [ $? != 0 ]; report load_failure_library $?
run unknown "$HEAD
decl design a = u1000.gds
exec count zz:L1_D0
exec count a:L1_D0
end"; [ $? = 1 ] && has unknown 'a:L1_D0 count=2$'; report exec_error_exit_status $?

for p in 0 64; do                       # streaming parts: same result, few parts
    ( cd "$WORK" && printf '%s\n' "$HEAD" 'decl design d = alt.gds' 'exec area d:L1_D0' 'exec count d:L2_D0' end > alt.ctr &&
      MAGPARSER_STREAM_PART_BOXES=$p "$EXE" alt.ctr 64 > alt$p.log 2>&1 ); rc=$?
    [ $rc = 0 ] && has alt$p 'd:L1_D0 .*[ =]40000( |$)' && has alt$p 'd:L2_D0 count=400$'
    report interleaved_parts_$p $? "(rc=$rc, see $WORK/alt$p.log)"
done
echo "== w7: $fails failure(s); work dir $WORK"
exit $fails
