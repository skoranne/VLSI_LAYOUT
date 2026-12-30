#!/bin/bash
# Any-angle polygons that meet only in points: TRAPBOOL.exe -pnum and MAGPARSER `exec measure`
# against KLayout's merge with min_coherence on (a common point joins neither polygons nor holes).
#   ./run_touch.sh [DIR]     env: TRAPBOOL, MAGPARSER (binaries), KLAYOUT (KLayout with Python)
set -u
HERE=$(cd "$(dirname "$0")" && pwd); SRC=$(cd "$HERE/../.." && pwd)
T=${1:-$HERE/out/touch}; mkdir -p "$T"; cd "$T" || exit 2
KL=${KLAYOUT:-klayout}; TB=${TRAPBOOL:-$SRC/TRAPBOOL.exe}; MP=${MAGPARSER:-$SRC/MAGPARSER.exe}
fail=0
"$KL" -b -r "$HERE/mk_touch.py" -rd out=touch.oas > gen.log 2>&1 || { echo "FAIL generator"; tail -3 gen.log; exit 2; }
"$TB" touch.oas out.oas 1/0 2/0 -ops A,OR -pnum pn > bool.log 2>&1 || { echo "FAIL TRAPBOOL"; tail -3 bool.log; fail=1; }
"$KL" -b -r "$HERE/kl_pnum_check.py" -rd fout=out.oas -rd pnum=pn -rd ops=A,OR -rd out=1000 > kl.log 2>&1
grep KLPNUM kl.log
n=$(grep -c "KLPNUM .*key_miss=0 area_diff=0 .*bbox_diff=0" kl.log)
[ "$n" = 2 ] || { echo "FAIL polygons differ from KLayout"; fail=1; }
# 2 x (6 diamonds + 2 wedges + bar + triangle + 4 squares + band + ring + 2 triangles) = 36
grep -q "op=A polys_kl=36 polys_ours=36 " kl.log || { echo "FAIL expected 36 polygons on 1/0"; fail=1; }
cat > m.ctr <<CTR
program touch
var temp_folder $T
var execution flat
var anyangle 1
decl design d = touch.oas
exec measure d:L1_D0
end
CTR
"$MP" m.ctr 16 > m.log 2>&1 || { echo "FAIL MAGPARSER"; fail=1; }
"$KL" -b -r "$SRC/regress/rotation/kl_measure.py" -rd f=touch.oas -rd layers=1/0 > klm.log 2>&1
a=$(grep -o "polygons=[0-9]* holes=[0-9]* vertices=[0-9]*" m.log | head -1); b=$(grep -o "polygons=[0-9]* holes=[0-9]* vertices=[0-9]*" klm.log | head -1)
echo "measure: MAGPARSER '$a'  KLayout '$b'"
[ -n "$a" ] && [ "$a" = "$b" ] || { echo "FAIL measure differs from KLayout"; fail=1; }
[ $fail -eq 0 ] && echo "ANY-ANGLE TOUCH REGRESSION PASSED" || echo "ANY-ANGLE TOUCH REGRESSION FAILED"
exit $fail
