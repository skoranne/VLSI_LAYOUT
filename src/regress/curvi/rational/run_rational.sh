#!/bin/bash
# run_rational.sh [WORKDIR] : exact rational golden for any-angle GROW / SHRINK / OVERUNDER / UNDEROVER
#   1. gen_cases.py      small cases whose exact offsets stay rational (Pythagorean bars, rational lenses)
#   2. kl_mkoas.py       OASIS inputs (KLayout >= 0.30 in the IIC-OSIC-TOOLS image, rootless podman)
#   3. MAGPARSER         GROW, SHRINK, the plain chains OU = SHRINK(GROW), UO = GROW(SHRINK), and the
#                        fused OVERUNDER / UNDEROVER (finer-grid intermediate); exact loop export
#   4. kl_cands.py       candidates: ours, KLayout's full composites (kl), KLayout's step on ours (klst)
#   5. cgal_morph_gold   exact rational result + tube check (H = 1 per step: vertex rounding + snap-rounded union)
# env: MAGPARSER_EXE (default ../../../MAGPARSER.exe), CGAL_ROOT, KL_MOUNT (default /scratch1), KL_IMAGE
# env MAGPARSER_MORPH_FUSE_K: refinement limit of the fused ops (default 1024 in the engine)
# exit status: number of tube failures of MAGPARSER's GROW, SHRINK and fused OVERUNDER/UNDEROVER
H=$(cd "$(dirname "$0")" && pwd)
W=$(readlink -f "${1:-$H/work}"); mkdir -p "$W"
MP=$(readlink -f "${MAGPARSER_EXE:-$H/../../../MAGPARSER.exe}")
CGAL=${CGAL_ROOT:-/scratch1/skoranne/OSS_EDA_TOOLS/cgal}
KL_MOUNT=${KL_MOUNT:-/scratch1}
KL_IMAGE=${KL_IMAGE:-docker.io/hpretl/iic-osic-tools:2026.08}
EXE=$H/cgal_morph_gold
if [ ! -x "$EXE" ] || [ "$H/cgal_morph_gold.cpp" -nt "$EXE" ]; then
  INC=$(ls -d "$CGAL"/*/include | sed 's/^/-I/' | tr '\n' ' ')
  g++ -O2 -std=c++17 -pthread $INC "$H/cgal_morph_gold.cpp" -o "$EXE" -lgmpxx -lgmp -lmpfr || exit 100
fi
kl() {
  podman run --rm -i --user 0:0 --security-opt label=disable -v "$KL_MOUNT:$KL_MOUNT" --entrypoint /bin/bash \
    "$KL_IMAGE" -lc "$1" 2>&1 | /usr/bin/grep -v '^\[INFO\]'
}
CASES=$(python3 "$H/gen_cases.py" "$W")
kl "klayout -b -r $H/kl_mkoas.py -rd shapes=$W/shapes.json -rd out=$W"
export OMP_STACKSIZE=1G; ulimit -s unlimited
KLJ=""
for c in $CASES; do
  shp=$(python3 -c "import json;print(json.load(open('$W/$c.json'))['shape'])")
  d=$(python3 -c "import json;v=json.load(open('$W/$c.json'))['d'];print(v[0]/v[1]/1000)")
  mkdir -p "$W/$c/tmp"
  cat > "$W/$c/run.ctr" <<CTR
program RATMORPH
var temp_folder $W/$c/tmp/
var temporary_layers 2
var anyangle 1
decl design x = $W/$shp.oas
decl memory m = nothing
exec init m:nothing
exec run m:g = x:1:0 GROW m:nothing $d
exec run m:s = x:1:0 SHRINK m:nothing $d
exec run m:ou = m:g SHRINK m:nothing $d
exec run m:uo = m:s GROW m:nothing $d
exec run m:fou = x:1:0 OVERUNDER m:nothing $d
exec run m:fuo = x:1:0 UNDEROVER m:nothing $d
exec oasout m:g $W/$c/g.oas 1 0
exec oasout m:s $W/$c/s.oas 1 0
exec oasout m:ou $W/$c/ou.oas 1 0
exec oasout m:uo $W/$c/uo.oas 1 0
exec oasout m:fou $W/$c/fou.oas 1 0
exec oasout m:fuo $W/$c/fuo.oas 1 0
end
CTR
  ( cd "$(dirname "$MP")" && MAGPARSER_OAS_LOOPS=1 "$MP" "$W/$c/run.ctr" 64 > "$W/$c/mag.log" 2>&1; echo "RC $?" >> "$W/$c/mag.log" )
  KLJ="$KLJ klayout -b -r $H/kl_cands.py -rd case=$W/$c.json -rd res=$W/$c -rd out=$W/${c}_c.json;"
done
kl "$KLJ"
fail=0
for c in $CASES; do
  echo "## $c ($(tail -1 "$W/$c/mag.log"))"
  "$EXE" "$W/${c}_c.json" --dump "$W/gold_$c.json" | tee "$W/$c/gold.log" | /usr/bin/grep -v '^=='
  n=$(sed -n 's/^== .*: \([0-9]*\) tube failure.*/\1/p' "$W/$c/gold.log"); fail=$((fail + ${n:-1}))
done
echo "== rational morphology golden: $(echo $CASES | wc -w) cases, $fail tube failure(s) of MAGPARSER (GROW, SHRINK, fused OU/UO)"
exit $fail
