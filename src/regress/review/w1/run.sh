#!/bin/bash
# Review workstream w1 (CTR interpreter) regressions: aliasing, empty operands / spill files,
# parser, DAG GC with tech aliases, design-db table, temp-file cleanup, TRS, FASCL overflow.
#
#   bash src/regress/review/w1/run.sh [MAGPARSER.exe]        exit status = number of failures
#
# Every test runs in its own fresh directory (copies of the inputs here), with a ./spill
# temp_folder. One PASS/FAIL line per test.
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
EXE=${1:-$HERE/../../../MAGPARSER.exe}
EXE=$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")
RULES=$(cd "$HERE/../../../.." && pwd)/relations_trs.rules
ROOT=$(mktemp -d /tmp/w1_review_XXXXXX)
fails=0

pass() { echo "PASS $1"; }
fail() { echo "FAIL $1: $2"; fails=$((fails+1)); }

# setup <name>: fresh work dir with the inputs; sets W
setup() {
  W=$ROOT/$1
  mkdir -p "$W/spill"
  cp "$HERE/w1.mag" "$HERE/tech_a.oas" "$W/"
}
# runctr <name> <ctr file> : runs MAGPARSER in $W, sets RC, log in $W/out.log
runctr() {
  ( cd "$W" && timeout 300 "$EXE" "$2" 64 > out.log 2>&1 )
  RC=$?
}
# simple self-checking test: must exit 0 (ASSERT_ZERO with abort level 2 inside)
selfcheck() {
  local t=$1
  setup "$t"; cp "$HERE/$t.ctr" "$W/"; runctr "$t" "$t.ctr"
  if [ $RC -ne 0 ]; then fail "$t" "rc=$RC ($(grep -a -m1 -E 'ERROR|fail|Segmentation|severe' "$W/out.log"))"; return 1; fi
  return 0
}

# --- Top-1: result written into its own operand
if selfcheck t01_alias_interact; then
  if grep -q "COUNT line=17 layer=m:ref count=2" "$W/out.log" && grep -q "COUNT line=17 layer=m:aa count=2" "$W/out.log"; then
    pass t01_alias_interact; else fail t01_alias_interact "unexpected counts / line numbers"; fi
fi
t=t13_alias_banded
setup $t; cp "$HERE/$t.ctr" "$W/"; python3 "$HERE/gen_big.py" "$W/big.mag"; runctr $t $t.ctr
if [ $RC -ne 0 ]; then fail $t "rc=$RC ($(grep -a -m1 -E 'ERROR|fail|Segmentation|severe' "$W/out.log"))"
elif ! grep -aq "COUNT line=.* layer=t:i count=20000" "$W/out.log"; then fail $t "unexpected count for t:i"
else pass $t; fi
if selfcheck t02_alias_grow_and; then
  if grep -q "AREA line=69 layer=t:e area=10800" "$W/out.log"; then pass t02_alias_grow_and
  else fail t02_alias_grow_and "GROW in place: wrong area"; fi
fi

# --- Top-2: empty operands, spill files
selfcheck t03_empty_operand && pass t03_empty_operand

t=t04_spill_rerun
setup $t; cp "$HERE/t04a_spill_writer.ctr" "$HERE/t04b_spill_reader.ctr" "$W/"
runctr $t t04a_spill_writer.ctr; rc1=$RC
left=$(ls "$W/spill" | wc -l)
# plant stale non-empty spill files under every name an older build would have used
( cd "$W" && for f in spill/t1_MTL_e spill/t1_MTL_f spill/t1_MTL_r spillt1_MTL_e; do printf 'x' > "$f"; done )
cp "$W/w1.mag" "$W/spill/t1_MTL_e.bin" 2>/dev/null
runctr $t t04b_spill_reader.ctr; rc2=$RC
if [ $rc1 -ne 0 ]; then fail $t "writer rc=$rc1"
elif [ "$left" -ne 0 ]; then fail $t "writer left $left spill file(s) behind"
elif [ $rc2 -ne 0 ]; then fail $t "reader rc=$rc2 ($(grep -a -m1 -E 'ERROR|fail' "$W/out.log"))"
else pass $t; fi

t=t05_temp_folder_join
if selfcheck $t; then
  stray=$(cd "$W" && ls -d spillt1_* 2>/dev/null | wc -l)
  left=$(ls "$W/spill" | wc -l)
  if [ "$stray" -ne 0 ]; then fail $t "spill files written next to the folder (spillt1_*)"
  elif [ "$left" -ne 0 ]; then fail $t "$left spill file(s) left in the temp folder"
  elif ! grep -q "Writing layer to FILE: ./spill/t1_MTL_e.p" "$W/out.log"; then fail $t "spill path not joined/unique"
  else pass $t; fi
fi

# --- Top-3: parser
t=t06_parser_ok
if selfcheck $t; then
  if grep -q "AREA line=24 layer=t:g4 area=3300" "$W/out.log" && grep -q "COUNT line=41 layer=t:q count=3" "$W/out.log"; then
    pass $t; else fail $t "unexpected GROW area / predicate count"; fi
fi
for f in "$HERE"/neg/*.ctr; do
  t=$(basename "$f" .ctr)
  exp=$(sed -n '1s/^# EXPECT: //p' "$f")
  setup "neg_$t"; cp "$f" "$W/"; runctr "$t" "$t.ctr"
  if [ $RC -eq 0 ]; then fail "neg/$t" "accepted (exit 0), expected an error: $exp"
  elif ! grep -aF -- "$exp" "$W/out.log" | grep -qv '^# EXPECT'; then fail "neg/$t" "rc=$RC but message missing: $exp"
  else pass "neg/$t"; fi
done

# --- Top-5: > 32 design dbs
t=t07_many_dbs
if selfcheck $t; then
  if grep -q "COUNT line=.* layer=m40:a count=" "$W/out.log"; then pass $t; else fail $t "no count"; fi
fi

# --- Top-4: GC with tech aliases
t=t08_tech_alias_gc
if selfcheck $t; then
  if grep -q "layer=d:L68_20 count=1" "$W/out.log"; then pass $t; else fail $t "d:L68_20 freed by GC"; fi
fi

# --- FASCL INT overflow is an error, not a wrap-around
t=t09_fascl_overflow
setup $t; cp "$HERE/$t.ctr" "$W/"; runctr $t $t.ctr
if [ $RC -eq 0 ]; then fail $t "overflow accepted"
elif grep -a "INT overflow in" "$W/out.log" | grep -qv "^# EXPECT"; then pass $t; else fail $t "rc=$RC without overflow message"; fi

# --- TRS must not treat `exec run PROPERTY:...` as a layer op
t=t10_trs_property
setup $t; cp "$HERE/$t.ctr" "$W/"
( cd "$W" && MAGPARSER_TRS_RULES="$RULES" timeout 300 "$EXE" $t.ctr 64 > out.log 2>&1 ); RC=$?
if [ ! -f "$RULES" ]; then echo "SKIP $t (no $RULES)"
elif [ $RC -ne 0 ]; then fail $t "rc=$RC"
elif grep -qE "^Ops before: +2$" "$W/out.log"; then pass $t
else fail $t "PROPERTY line counted as a TRS op ($(grep 'Ops before' "$W/out.log"))"; fi

# --- Top-12: m4 temp file removed on error exits; CTR path is not shell code
t=t11_m4_cleanup
setup $t
marker="w1_m4_marker_$$_$RANDOM"
printf 'program %s\nfrobnicate\nend\n' "$marker" > "$W/bad.ctr"
runctr $t bad.ctr
if [ $RC -eq 0 ]; then fail $t "bad CTR accepted"
elif grep -lsq "$marker" /tmp/MAGPARSER/* 2>/dev/null; then fail $t "m4 temp file left in /tmp/MAGPARSER"
else pass $t; fi

t=t12_ctr_path_injection
setup $t
inj="inj'\$(touch PWNED)\`touch PWNED2\`.ctr"
printf 'program inj\nvar temp_folder ./spill\nend\n' > "$W/$inj"
runctr $t "$inj"
if [ -e "$W/PWNED" ] || [ -e "$W/PWNED2" ]; then fail $t "CTR file name executed by the shell"
elif [ $RC -ne 0 ]; then fail $t "rc=$RC for a valid CTR with quotes in its name"
else pass $t; fi

echo "== w1: $fails failure(s); work dirs in $ROOT"
exit $fails
