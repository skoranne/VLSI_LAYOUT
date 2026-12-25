#!/bin/bash
# Regression of src/ctr_macros.m4.
#   1. demo.ctr expands (m4 alone) to demo.expanded.golden; no m4 diagnostics
#   2. macro names without "(" are left alone
#   3. with MAGPARSER.exe: the expanded program runs (exit 0, no ASSERT_ZERO failure), the rule
#      counts are those of demo.rules.golden, and the annotations are in the property tables
# Usage: run_ctr_m4_regression.sh [MAGPARSER.exe]   (default ../../MAGPARSER.exe; step 3 is skipped without it)
#        UPDATE=1 rewrites the two golden files.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$HERE/../.." && pwd)
EXE=${1:-$SRC/MAGPARSER.exe}
WORK=$(mktemp -d "${TMPDIR:-/tmp}/ctr_m4_XXXXXX")
trap 'rm -rf "$WORK"' EXIT
fails=0
pass() { echo "PASS  $1"; }
fail() { echo "FAIL  $1"; fails=$((fails+1)); }
export M4PATH=$SRC
cd "$HERE"

CTR_M4_OUT=OUT/ m4 demo.ctr > "$WORK/demo.exp" 2> "$WORK/m4.err"
if [ -s "$WORK/m4.err" ]; then fail "m4 diagnostics: $(head -1 "$WORK/m4.err")"; else pass "m4 expands demo.ctr without diagnostics"; fi
[ "${UPDATE:-0}" = 1 ] && cp "$WORK/demo.exp" demo.expanded.golden
nin=$(/usr/bin/grep -c . demo.ctr)
nout=$(/usr/bin/grep -c . "$WORK/demo.exp")
if cmp -s "$WORK/demo.exp" demo.expanded.golden; then pass "expansion equals demo.expanded.golden ($nin lines -> $nout)"; else fail "expansion differs from demo.expanded.golden"; fi
if /usr/bin/grep -q '^# Bare words such as UNION, OUT and RULE are not expanded; only NAME( is.$' "$WORK/demo.exp"; then pass "macro names in a comment are left alone"; else fail "a macro name in a comment was expanded"; fi
cat > "$WORK/bare.ctr" <<'EOF'
include(`ctr_macros.m4')dnl
x UNION y OUT RULE NOTE z
EOF
bare=$(m4 "$WORK/bare.ctr" 2>&1)
if [ "$bare" = "x UNION y OUT RULE NOTE z" ]; then pass "bare macro names are left alone"; else fail "bare names: $bare"; fi

if [ ! -x "$EXE" ]; then
  echo "SKIP  $EXE not found: run steps skipped"
else
  mkdir -p "$WORK/run"
  cp demo.ctr "$SRC/INV.mag" "$WORK/run/"
  cd "$WORK/run"
  CTR_M4_OUT=./ "$EXE" demo.ctr 64 > run.log 2>&1
  rc=$?
  if [ $rc = 0 ]; then pass "MAGPARSER exit status 0"; else fail "MAGPARSER exit status $rc"; cp run.log "$HERE/last_run.log"; fi
  if /usr/bin/grep -q 'ASSERT_ZERO fail\|Aborting RUN\|^ERROR' run.log; then fail "ASSERT_ZERO failure or ERROR in the log"; else pass "no ASSERT_ZERO failure, no ERROR"; fi
  /usr/bin/grep '^MEASURE .*layer=t1:\(m1_w\|m1_s\|m1_a\|nd_enc\|np\|gate_m1\) ' run.log | sed 's/.*layer=t1:\([a-z0-9_]*\) .*polygons=\([0-9]*\) .*/\1=\2/' > rules.got
  [ "${UPDATE:-0}" = 1 ] && cp rules.got "$HERE/demo.rules.golden"
  got=$(tr '\n' ' ' < rules.got)
  if cmp -s rules.got "$HERE/demo.rules.golden"; then pass "rule violations (polygons): $got"; else fail "rule violations: got $got"; fi
  if head -1 viol_m1_a.csv | /usr/bin/grep -q 'RULE,DESC,SRC,LIMIT,A_UM2,X1,Y1,X2,Y2$'; then pass "rule properties in viol_m1_a.csv"; else fail "viol_m1_a.csv header"; fi
  if /usr/bin/grep -q '"m1_a","metal 1 area, minimum 0.003","d1:metal1"' viol_m1_a.csv; then pass "RULE / DESC / SRC values (a description with a comma)"; else fail "viol_m1_a.csv values"; fi
  if head -1 sel.csv | /usr/bin/grep -q 'A_UM2,P_UM,W_UM,H_UM,NVERT,PNUM,SIZE_CLASS,NOTE,STEP$'; then pass "annotation properties in sel.csv"; else fail "sel.csv header: $(head -1 sel.csv)"; fi
  if /usr/bin/grep -q '"metal 1 over n diffusion, selected",3$' sel.csv; then pass "NOTE and TAG values"; else fail "sel.csv values"; fi
  for f in sel.oas work.oas viol_m1_w.oas viol_np.oas; do
    [ -s $f ] || fail "$f not written"
  done
  if /usr/bin/grep -q 'INFO: OASIS layer sel -> 68/20 : [0-9]* polygons, 9 properties' run.log; then pass "sel.oas written with 9 properties"; else fail "sel.oas properties"; fi
  if [ -x "$SRC/db/db_propnames" ]; then
    "$SRC/db/db_propnames" sel.oas > propnames.log 2>&1
    miss=0
    for p in NOTE SIZE_CLASS A_UM2 STEP; do
      /usr/bin/grep -q "$p" propnames.log || miss=1
    done
    if [ $miss = 0 ]; then pass "property names read back from sel.oas (db_propnames)"; else fail "property names missing in sel.oas"; fi
  fi
fi
if [ $fails = 0 ]; then echo "ctr_m4: PASS"; else echo "ctr_m4: FAIL ($fails)"; fi
exit $fails
