#!/usr/bin/env bash
# Keyhole hole cutting regression (src/db/keyhole.{hpp,cpp}).
#   run_keyhole_regression.sh [--perf] [--no-klayout]
# 1. db_keyhole_test: rectilinear (meshes, L/U/T/C/staircase holes, corner contacts, collinear
#    cut rows, islands to depth 3) and curvilinear / any-angle (perforated disks with nested
#    islands, aligned circle grids, rotated rectangles, stars, concentric annuli to depth 5)
#    cases, each checked by keyhole::validate (no crossings, cut sides exactly reversed, exact
#    area) and rectilinear-in/rectilinear-out; --perf adds 100k-hole and 40k-hole cases.
# 2. KLayout: keyholed polygons XOR the nesting-rule region D0 - (D1 - (D2 - ...)) = empty,
#    for every db_keyhole_test case and every MEMS and Persian curvilinear DXF case
#    (db_dxf2oas --keyhole against db_dxf2oas depth datatypes).
# Exit status = number of failures.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DB="$HERE/../../db"
for t in db_keyhole_test db_dxf2oas; do
  [ -x "$DB/$t" ] || { echo "[FAIL] keyhole: $DB/$t not built (make -C src/db $t)"; exit 1; }
done
OUT="$(mktemp -d)"; trap 'rm -rf -- "${OUT:?}"' EXIT
perf=""; klay=1
for a in "$@"; do
  case "$a" in --perf) perf="--perf";; --no-klayout) klay=0;; esac
done
command -v klayout > /dev/null || klay=0
mkdir -p "$OUT/cases" "$OUT/dxf"
"$DB/db_keyhole_test" $perf $([ $klay = 1 ] && echo --oas "$OUT/cases")
fails=$?
if [ $klay = 1 ]; then
  r="$(klayout -b -r "$HERE/kl_keyhole_check.py" -rd files="$(ls "$OUT"/cases/*.oas | tr '\n' ' ')" 2>&1)"
  echo "$r" | grep KLKEYHOLE
  n=$(echo "$r" | sed -n 's/^KLKEYHOLE RESULT failures=\([0-9]*\)/\1/p'); fails=$((fails + ${n:-1}))
  python3 "$HERE/../dxf/gen_mems_dxf.py" "$OUT/dxf" > /dev/null || { echo "[FAIL] keyhole: DXF generator"; exit $((fails + 1)); }
  python3 "$HERE/../curvi/gen_persian.py" "$OUT/dxf" --fold 5,6,7,8,10,12,16 --rot 0,7.3 > /dev/null ||
    { echo "[FAIL] keyhole: Persian generator"; exit $((fails + 1)); }
  for d in "$OUT"/dxf/*.dxf; do
    b="${d%.dxf}"; c="$(basename "$b")"
    lm=(); [ -f "$b.layermap" ] && lm=(--layermap "$b.layermap")
    "$DB/db_dxf2oas" "$d" "$b.nest.oas" "${lm[@]}" > /dev/null &&
      "$DB/db_dxf2oas" "$d" "$b.kh.oas" "${lm[@]}" --keyhole > "$b.kh.log" ||
      { echo "[FAIL] db_dxf2oas $c"; fails=$((fails + 1)); continue; }
    grep WARNING "$b.kh.log" | sed "s/^/    $c: /"
    r="$(klayout -b -r "$HERE/kl_keyhole_check.py" -rd files="$b.kh.oas" -rd dfile="$b.nest.oas" 2>&1)"
    echo "$r" | grep 'KLKEYHOLE .*FAIL'
    n=$(echo "$r" | sed -n 's/^KLKEYHOLE RESULT failures=\([0-9]*\)/\1/p')
    h=$(awk '{for(i=1;i<=NF;i++) if($i ~ /^holes=/){split($i,a,"="); s+=a[2]}} END{print s+0}' "$b.kh.log")
    if [ "${n:-1}" = 0 ]; then echo "[PASS] klayout dxf $c ($(grep -c '^KEYHOLE' "$b.kh.log") layer(s), $h holes)"
    else echo "[FAIL] klayout dxf $c"; fails=$((fails + ${n:-1})); fi
  done
fi
echo "== keyhole regression: $fails failure(s) =="
exit "$fails"
