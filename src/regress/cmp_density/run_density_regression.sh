#!/usr/bin/env bash
# CMP density regression: MAGPARSER `exec density` vs the KLayout reference
# (../ebeam_mc/sky130_cmp_metalfill.py), and the KLayout dummy fill re-checked by MAGPARSER.
#   run_density_regression.sh [MAGPARSER.exe] [workdir]        exit 0 = pass
# Needs klayout (Python macros) on PATH or $KLAYOUT.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$HERE/../.." && pwd)
EXE=${1:-$SRC/MAGPARSER.exe}
WD=${2:-$(mktemp -d -t cmpdens.XXXXXX)}
KL=${KLAYOUT:-klayout}
mkdir -p "$WD"; cd "$WD" || exit 2
fail=0
"$KL" -b -r "$HERE/mk_density_case.py" -rd out="$WD/cmp.oas" || exit 2
"$KL" -b -r "$SRC/regress/ebeam_mc/sky130_cmp_metalfill.py" -rd in="$WD/cmp.oas" -rd layers=met1,met2 \
    -rd csv="$WD/kl" -rd fill=1 -rd out="$WD/fill.oas" -rd report="$WD/kl_report.txt" > kl.log 2>&1
grep -q '^RESULT PASS' kl.log || { echo "FAIL: KLayout fill did not reach the density limits"; cat kl.log; fail=1; }
cat > dens.ctr <<CTR
program cmp_density
var temp_folder $WD/tmp/
decl design d = $WD/cmp.oas
decl design f = $WD/fill.oas
decl memory t = nothing
exec density d:68:20 700 0.70 1.0 step=70 extent=0,0,1500,1200 csv=$WD/mp_met1.csv
exec density d:69:20 700 0.70 1.0 step=70 extent=0,0,1500,1200 csv=$WD/mp_met2.csv
exec run t:m1 = f:68:20 + f:68:99
exec run t:m2 = f:69:20 + f:69:99
exec density t:m1 700 0.70 1.0 step=70 extent=0,0,1500,1200 fail=1
exec density t:m2 700 0.70 1.0 step=70 extent=0,0,1500,1200 fail=1
end
CTR
mkdir -p tmp
"$EXE" dens.ctr 64 > mp.log 2>&1 || { echo "FAIL: MAGPARSER rc=$?"; tail -20 mp.log; fail=1; }
[ "$(grep -c 'CMP_DENSITY: FAIL' mp.log)" = 2 ] || { echo "FAIL: expected the unfilled layers to FAIL"; fail=1; }
[ "$(grep -c 'CMP_DENSITY: PASS' mp.log)" = 2 ] || { echo "FAIL: expected the filled layers to PASS"; fail=1; }
for L in met1 met2; do
  python3 - "$WD/kl_$L.csv" "$WD/mp_$L.csv" <<'PY' || fail=1
import sys, csv
a = list(csv.DictReader(open(sys.argv[1]))); b = list(csv.DictReader(open(sys.argv[2])))
key = lambda r: (round(float(r['x0_um']), 3), round(float(r['y0_um']), 3))
A = {key(r): float(r['density']) for r in a}; B = {key(r): float(r['density']) for r in b}
d = max((abs(A[k] - B.get(k, -1)) for k in A), default=1)
ok = len(A) == len(B) > 0 and set(A) == set(B) and d < 2e-6
print("%s windows kl=%d mp=%d max|diff|=%.3g %s" % (sys.argv[1].split('_')[-1], len(A), len(B), d, "OK" if ok else "MISMATCH"))
sys.exit(0 if ok else 1)
PY
done
grep 'CMP_DENSITY line' -A1 mp.log
[ $fail = 0 ] && echo "PASS cmp_density ($WD)" || echo "FAIL cmp_density ($WD)"
exit $fail
