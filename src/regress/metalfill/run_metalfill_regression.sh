#!/bin/bash
# Metal-fill regression (db/metal_fill.cpp: db_metalfill, MAGPARSER `exec metalfill`).
#   run_metalfill_regression.sh [MAGPARSER.exe] [workdir]
# Needs: make -C src/db db_metalfill db_drc; klayout with Python (or $KLAYOUT); julia (optional, the
# field-solver check of the timing model); KLDRC=1 also runs the open_pdks sky130A_mr.drc deck in
# docker (kl_drc.sh) on a filled case.  Exit status = number of failures.
#  1. fill_cap_fdm.jl: the coupling estimate bounds a 2-D field solution (met1, met3; lateral, above, below)
#  2. synthetic SKY130-like blocks (mk_fill_case.py, 3 seeds) x 6 pattern sets: self-check PASS,
#     exec-drc markers after == before, kl_fill_check.py PASS, kl_lvs_check.py PASS
#  3. mutations (MF_MUTATE): keep (5 nm keepout) and gap (5 nm fill gap) must be caught by the
#     self-check and by the DRC deck; touch (fill abutting conductors) by the self-check and LVS
#  4. MAGPARSER CTR flow (sky130_fill.ctr): METALFILL: PASS, DRC markers unchanged, exec density
#     windows of design+fill == the fill engine's own window densities
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"; SRC="$(cd "$HERE/../.." && pwd)"; DB="$SRC/db"
EXE="${1:-$SRC/MAGPARSER.exe}"; WORK="${2:-$(mktemp -d "${TMPDIR:-/tmp}/metalfill.XXXXXX")}"
KL="${KLAYOUT:-klayout}"
mkdir -p "$WORK"; fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*"; fail=$((fail+1)); }

# 1. timing model vs field solver
if command -v julia > /dev/null; then
    julia "$HERE/fill_cap_fdm.jl" > "$WORK/fdm.log" 2>&1 && ok "timing model bounds the FDM field solution ($(grep -c ' ok' "$WORK/fdm.log") cases)" \
        || { grep FAIL "$WORK/fdm.log"; bad "fill_cap_fdm.jl"; }
else echo "SKIP fill_cap_fdm.jl (no julia)"; fi

# 2. patterns x seeds
PATS=("default|"
      "slot|passes=slot:5.0:0.6:0.8:0.8:0.4,square:0.6:0.3:0.5 met3.passes=slot:5.0:0.6:0.8:0.8:0.4 met4.passes=slot:5.0:0.6:0.8:0.8:0.4 met5.passes=square:3.0:1.6:3.0"
      "bar|passes=bar:4.0:0.6:0.4:0.6 met3.passes=bar:4.0:0.6:0.4:0.6 met4.passes=bar:4.0:0.6:0.4:0.6 met5.passes=bar:6.0:2.0:1.6:1.6"
      "brick|passes=brick:4.0:0.6:0.4:0.6,square:0.6:0.3:0.5 met3.passes=brick:4.0:0.6:0.4:0.6 met4.passes=brick:4.0:0.6:0.4:0.6 met5.passes=brick:6.0:2.0:1.6:1.6"
      "track|passes=track:0.40:0.40:0.5:2:10 met3.passes=track:0.6:0.4:0.6:2:10 met4.passes=track:0.6:0.4:0.6:2:10 met5.passes=track:2.0:1.6:1.6:2:12"
      "stagger_dense|passes=stagger:1.2:0.3:0.5,square:0.5:0.3:0.5 met3.passes=stagger:1.2:0.4:0.6,square:0.8:0.4:0.6 met4.passes=stagger:1.2:0.4:0.6,square:0.8:0.4:0.6 met5.passes=stagger:2.0:1.6:1.6 dc_max=0.10")
for s in 1 2 3; do
    d="$WORK/s$s"; mkdir -p "$d"
    "$KL" -b -r "$HERE/mk_fill_case.py" -rd out="$d/case.gds" -rd seed=$s > /dev/null 2>&1 || { bad "generate seed $s"; continue; }
    "$DB/db_drc" "$d/case.gds" csv="$d/before.csv" quiet=1 > /dev/null 2>&1
    for p in "${PATS[@]}"; do
        n="${p%%|*}"; o="${p#*|}"; e="$d/$n"; mkdir -p "$e"
        "$DB/db_metalfill" "$d/case.gds" $o out="$e/fill.oas" merged="$e/merged.oas" merged_drawn=1 csv="$e/f" > "$e/fill.log" 2>&1
        rc=$?
        "$DB/db_drc" "$e/merged.oas" csv="$e/after.csv" quiet=1 > /dev/null 2>&1
        same=$(diff <(sort "$d/before.csv") <(sort "$e/after.csv")> /dev/null && echo 1 || echo 0)
        "$KL" -b -r "$HERE/kl_fill_check.py" -rd orig="$d/case.gds" -rd fill="$e/fill.oas" -rd merged="$e/merged.oas" -rd csv="$e/f" > "$e/klfill.log" 2>&1
        "$KL" -b -r "$HERE/kl_lvs_check.py" -rd orig="$d/case.gds" -rd fill="$e/fill.oas" > "$e/kllvs.log" 2>&1
        nf=$(awk '/METALFILL total:/{print $3}' "$e/fill.log")
        if [ $rc -eq 0 ] && [ $same = 1 ] && grep -q 'KLFILL RESULT PASS' "$e/klfill.log" && grep -q 'KLLVS.*PASS' "$e/kllvs.log"; then
            ok "seed $s $n: $nf fill shapes, self-check PASS, DRC markers unchanged, KLayout fill + LVS checks PASS"
        else
            bad "seed $s $n: rc=$rc drc_same=$same $(grep -h 'RESULT\|KLLVS' "$e/klfill.log" "$e/kllvs.log" | tr '\n' ' ') (see $e)"
        fi
    done
done

# 3. mutations
d="$WORK/s1"
for m in keep gap touch; do
    e="$d/mut_$m"; mkdir -p "$e"
    MF_MUTATE=$m "$DB/db_metalfill" "$d/case.gds" layers=met1,met3 timing=0 out="$e/fill.oas" merged="$e/merged.oas" merged_drawn=1 > "$e/fill.log" 2>&1
    rc=$?
    "$DB/db_drc" "$e/merged.oas" csv="$e/after.csv" quiet=1 > /dev/null 2>&1
    nb=$(grep -c . "$d/before.csv"); na=$(grep -c . "$e/after.csv")
    "$KL" -b -r "$HERE/kl_lvs_check.py" -rd orig="$d/case.gds" -rd fill="$e/fill.oas" > "$e/kllvs.log" 2>&1
    case $m in
        keep|gap) [ $rc -ne 0 ] && [ $na -gt $nb ] && ok "mutation $m caught: self-check FAIL, DRC $((nb-1)) -> $((na-1)) markers" \
                      || bad "mutation $m not caught (rc=$rc, markers $nb -> $na)";;
        touch) [ $rc -ne 0 ] && grep -q 'KLLVS.*FAIL' "$e/kllvs.log" && ok "mutation touch caught: self-check FAIL, $(grep -o 'design nets.*' "$e/kllvs.log")" \
                      || bad "mutation touch not caught (rc=$rc, $(cat "$e/kllvs.log"))";;
    esac
done

# 4. MAGPARSER CTR flow
if [ -x "$EXE" ]; then
    e="$d/ctr"; mkdir -p "$e"
    MF_DESIGN="$d/case.gds" MF_WORK="$e" MF_DIE=0,0,160,160 MF_OPTS="" "$EXE" "$HERE/sky130_fill.ctr" 64 > "$e/run.log" 2>&1
    rc=$?
    same=$(diff <(sort "$e/before_drc.csv") <(sort "$e/after_drc.csv")> /dev/null && echo 1 || echo 0)
    dens=$(python3 - "$e" <<'EOF'
import csv, sys
e = sys.argv[1]; worst = 0.0; n = 0
for k, nm in enumerate(["met1", "met2", "met3", "met4", "met5"], 1):
    a = list(csv.DictReader(open("%s/after_m%d.csv" % (e, k))))
    b = list(csv.DictReader(open("%s/fill_%s_after.csv" % (e, nm))))
    assert len(a) == len(b)
    for x, y in zip(a, b):
        worst = max(worst, abs(float(x["density"]) - float(y["density"]))); n += 1
print("%d %.2e" % (n, worst))
EOF
)
    if [ $rc -eq 0 ] && grep -q 'METALFILL: PASS' "$e/run.log" && [ $same = 1 ] && awk -v w="${dens#* }" 'BEGIN{exit !(w < 2e-6)}'; then
        ok "MAGPARSER sky130_fill.ctr: METALFILL PASS, DRC markers unchanged, exec density == fill engine on ${dens% *} windows (max diff ${dens#* })"
    else bad "MAGPARSER CTR flow (rc=$rc drc_same=$same density=$dens, see $e/run.log)"; fi
    if [ "${KLDRC:-0}" = 1 ]; then
        "$HERE/kl_drc.sh" "$e/merged.oas" "$e/kl.lyrdb" FILLCASE > "$e/kl.log" 2>&1
        python3 "$SRC/regress/drc/compare_drc.py" "$e/kl.lyrdb" "$e/after_drc.csv" --tol 0 | tail -1 | grep -q 'rules_differing=0' \
            && ok "KLayout sky130A_mr.drc on design+fill == exec drc" || bad "KLayout deck differs ($e/kl.lyrdb)"
    fi
else echo "SKIP MAGPARSER CTR flow ($EXE not found)"; fi

if [ $fail -eq 0 ]; then echo "METALFILL REGRESSION PASS"; rm -rf "$WORK"; else echo "METALFILL REGRESSION FAIL ($fail) work=$WORK"; fi
exit $fail
