#!/bin/bash
# Metal fill on real SKY130 designs through the CTR flow (sky130_fill.ctr) plus the independent checks.
#   run_sky130_designs.sh WORKDIR design_flat.oas[:x0,y0,x1,y1] ...    (die in um; default: prBoundary)
# Environment: EXE (MAGPARSER.exe), KLAYOUT (klayout with Python), KLDRC=1 to also run the open_pdks
# sky130A_mr.drc deck in docker on the filled design (kl_drc.sh), MF_OPTS (extra exec metalfill options).
# Per design: DRC markers before == after (exec drc), the KLayout deck == exec drc on the filled design
# (KLDRC=1), kl_fill_check.py (LVS isolation, keepout, width/space/area/hole/grid, die, glass, drawn
# XOR, density windows), kl_lvs_check.py (net count with fill == nets + fill polygons).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"; SRC="$(cd "$HERE/../.." && pwd)"
EXE="${EXE:-$SRC/MAGPARSER.exe}"; KL="${KLAYOUT:-klayout}"
WORK="$1"; shift
mkdir -p "$WORK"
fail=0
printf "%-10s %8s %8s %9s %7s %7s %7s %7s %s\n" design shapes fill time drc_b drc_a kl_drc fillchk lvs
for spec in "$@"; do
    f="${spec%%:*}"; die=""; [ "$spec" != "$f" ] && die="${spec#*:}"
    d="$(basename "$f" .oas)"; d="${d%_flat}"; W="$WORK/$d"; mkdir -p "$W"
    top="$("$SRC/db/db_oas_stats" "$f" | awk '/^TOP/{print $2; exit}')"
    if [ -z "$die" ]; then
        die="$("$SRC/db/db_oas_stats" "$f" | awk '/^LAYER 235 4 /{printf "%.3f,%.3f,%.3f,%.3f", $5/1000, $6/1000, $7/1000, $8/1000}')"
    fi
    t0=$(date +%s.%N)
    MF_DESIGN="$f" MF_WORK="$W" MF_DIE="$die" MF_OPTS="${MF_OPTS:-}" "$EXE" "$HERE/sky130_fill.ctr" 64 > "$W/run.log" 2>&1
    rc=$?; t1=$(date +%s.%N)
    [ $rc -eq 0 ] && grep -q 'METALFILL: PASS' "$W/run.log" || { echo "FAIL $d: MAGPARSER rc=$rc (see $W/run.log)"; fail=$((fail+1)); }
    nb=$(grep -c . "$W/before_drc.csv"); na=$(grep -c . "$W/after_drc.csv")
    if ! diff <(sort "$W/before_drc.csv") <(sort "$W/after_drc.csv") > /dev/null; then echo "FAIL $d: DRC markers changed"; fail=$((fail+1)); fi
    kd="-"
    if [ "${KLDRC:-0}" = 1 ]; then
        "$HERE/kl_drc.sh" "$W/merged.oas" "$W/after_kl.lyrdb" "$top" 24g > "$W/kl_drc.log" 2>&1
        kd=$(python3 "$SRC/regress/drc/compare_drc.py" "$W/after_kl.lyrdb" "$W/after_drc.csv" --tol 0 | awk '/^TOTAL/{print ($4=="rules_differing=0")?"same":"DIFF"}')
        [ "$kd" = same ] || { echo "FAIL $d: KLayout deck differs (see $W/after_kl.lyrdb)"; fail=$((fail+1)); }
    fi
    "$KL" -b -r "$HERE/kl_fill_check.py" -rd orig="$f" -rd fill="$W/fill.oas" -rd merged="$W/merged.oas" -rd csv="$W/fill" > "$W/klfill.log" 2>&1
    fc=$(grep -q 'KLFILL RESULT PASS' "$W/klfill.log" && echo PASS || echo FAIL); [ $fc = PASS ] || fail=$((fail+1))
    "$KL" -b -r "$HERE/kl_lvs_check.py" -rd orig="$f" -rd fill="$W/fill.oas" > "$W/kllvs.log" 2>&1
    lv=$(grep -q 'KLLVS.*PASS' "$W/kllvs.log" && echo PASS || echo FAIL); [ $lv = PASS ] || fail=$((fail+1))
    nsh=$(awk '/METALFILL input/{for(i=1;i<=NF;i++) if($i=="boxes") print $(i-1)}' "$W/run.log" | head -1)
    nf=$(awk '/METALFILL total:/{print $3}' "$W/run.log")
    printf "%-10s %8s %8s %8.1fs %7d %7d %7s %7s %s\n" "$d" "$nsh" "$nf" "$(echo "$t1 - $t0" | bc)" $((nb-1)) $((na-1)) "$kd" "$fc" "$(grep -o 'design nets=.*' "$W/kllvs.log")"
done
[ $fail -eq 0 ] && echo "SKY130 METALFILL DESIGNS PASS" || echo "SKY130 METALFILL DESIGNS FAIL ($fail)"
exit $fail
