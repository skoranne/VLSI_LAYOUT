#!/bin/bash
# Hierarchical DIMENSIONAL checks (WIDTH / SPACE / ENCLOSURE, several thresholds in one pass) and
# POLYGON / EDGE predicates (AREA, PERIMETER, BBOX_MIN/MAX, RECT, EDGE_LENGTH, NOT_*): FLAT vs
# HIERARCHICAL vs KLayout.
#   run_hierdim_regression.sh [n_dags] [seed] [MAGPARSER.exe]
# 1. test_hier_dim: dim_flat vs pixel oracle, decomposition, D4 x Z^2 equivariance, multi-threshold
#    == single threshold, hierarchical vs flat on random DAGs and on the exhaustive placement space;
#    the same for the predicates.  Mutation check: a SPACE halo one short of dmax must be caught.
# 2. Per KLayout-generated metal/via design (mk_hierdim_case.py, several seeds):
#    db_hierbool --verify (hierarchical == flat, every threshold == its single-threshold run), then
#    kl_hierdim_check.py / kl_hierpred_check.py (independent KLayout reference, XOR 0).
# 3. MAGPARSER CTR A/B: flat DIM_* / POLY_<pred> (var hier_bool_run 0) vs hierarchical (hier_bool_run 1,
#    must take the hierarchical path) vs the db_hierbool result of step 2; XOR + ASSERT_ZERO.
# Needs: make -C src/db db_hierbool test_hier_dim; klayout with Python on PATH (or $KLAYOUT).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DB="$(cd "$HERE/../.." && pwd)"
KL="${KLAYOUT:-klayout}"
N="${1:-60}"; SEED="${2:-7}"; EXE="${3:-$DB/../MAGPARSER.exe}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/hierdim.XXXXXX")"
fail=0
"$DB/test_hier_dim" "$N" "$SEED" > "$WORK/unit.log" 2>&1 || { echo "FAIL test_hier_dim (see $WORK/unit.log)"; fail=$((fail+1)); }
tail -1 "$WORK/unit.log"
if HB_DIM_MUTATE=1 HB_DIM_NO_EXHAUSTIVE=1 "$DB/test_hier_dim" 20 "$SEED" > "$WORK/mut.log" 2>&1; then
    echo "FAIL mutation (SPACE halo dmax-1) not detected"; fail=$((fail+1))
else echo "mutation SPACE halo dmax-1: detected ($(tail -1 "$WORK/mut.log"))"; fi
THR="2,3,5,8,12"
PSPEC="AREA:0:200 NOT_AREA:0:200 PERIMETER:20:60 NOT_PERIMETER:20:60 BBOX_MIN:0:8 NOT_BBOX_MIN:0:8 BBOX_MAX:20:-1 NOT_BBOX_MAX:20:-1 RECT:0:-1 NOT_RECT:0:-1 EDGE_LENGTH:0:5 NOT_EDGE_LENGTH:0:5"
for s in 5 11 23; do
    d="$WORK/s$s"; mkdir -p "$d"
    "$KL" -b -r "$HERE/mk_hierdim_case.py" -rd out="$d/case.oas" -rd seed=$s > /dev/null 2>&1 \
        || { echo "FAIL generate seed $s"; fail=$((fail+1)); continue; }
    nv=0
    for op in WIDTH SPACE ENCLOSURE; do
        if "$DB/db_hierbool" --verify --thresholds $THR "$d/case.oas" "$d/d_$op.oas" $op 1:0 2:0 100:0 > "$d/$op.log" 2>&1 \
           && grep -q 'verify OK: 1/1' "$d/$op.log"; then nv=$((nv+1))
        else echo "FAIL seed $s $op flat-vs-hier (see $d/$op.log)"; fail=$((fail+1)); fi
        "$DB/db_hierbool" --thresholds 5 "$d/case.oas" "$d/one_$op.oas" $op 1:0 2:0 100:0 > /dev/null 2>&1 || fail=$((fail+1))
    done
    for it in $PSPEC; do
        IFS=: read op lo hi <<< "$it"; r="$lo"; [ "$hi" != "-1" ] && r="$lo,$hi"
        if "$DB/db_hierbool" --verify --range "$r" "$d/case.oas" "$d/p_$op.oas" $op 1:0 2:0 100:0 > "$d/$op.log" 2>&1 \
           && grep -q 'verify OK: 1/1' "$d/$op.log"; then nv=$((nv+1))
        else echo "FAIL seed $s $op flat-vs-hier (see $d/$op.log)"; fail=$((fail+1)); fi
    done
    echo "seed $s: flat-vs-hier verify OK for $nv ops (dimensional checks x 5 thresholds in one pass, 12 predicates)"
    "$KL" -b -r "$HERE/kl_hierdim_check.py" -rd inp="$d/case.oas" -rd dir="$d" -rd thr=$THR > "$d/kld.log" 2>&1
    tail -1 "$d/kld.log"; grep -q 'KLDIM RESULT PASS' "$d/kld.log" || { grep MISMATCH "$d/kld.log"; fail=$((fail+1)); }
    "$KL" -b -r "$HERE/kl_hierpred_check.py" -rd inp="$d/case.oas" -rd dir="$d" -rd spec="${PSPEC// /,}" > "$d/klp.log" 2>&1
    tail -1 "$d/klp.log"; grep -q 'KLPRED RESULT PASS' "$d/klp.log" || { grep MISMATCH "$d/klp.log"; fail=$((fail+1)); }
    if [ -x "$EXE" ]; then
        mkdir -p "$d/tmp"
        # CTR values are in user units (dbu 0.001): 0.005 = 5 dbu, area 0.0002 = 200 dbu^2
        OPS=("DIM_WIDTH nothing 0.005|one_WIDTH" "DIM_SPACE nothing 0.005|one_SPACE" "DIM_ENCLOSURE d:2:0 0.005|one_ENCLOSURE"
             "POLY_AREA nothing 0 0.0002|p_AREA" "POLY_NOT_PERIMETER nothing 0.02 0.06|p_NOT_PERIMETER"
             "POLY_BBOX_MAX nothing 0.02|p_BBOX_MAX" "POLY_RECT nothing|p_RECT" "POLY_EDGE_LENGTH nothing 0 0.005|p_EDGE_LENGTH")
        {
            echo "program dim_ab"; echo "var temp_folder $d/tmp/"; echo "var abort_on_assert_zero 1"
            echo "decl design d = $d/case.oas"; echo "decl memory f = nothing"; echo "decl memory h = nothing"
            echo "var execution flat"   # flat reference (hierarchical is the default)
            # an empty reference (no violations) cannot be loaded as a design: assert empty instead
            i=0; for o in "${OPS[@]}"; do i=$((i+1)); ref="$d/${o#*|}.oas"
                if "$DB/db_extent" "$ref" 2>&1 | grep -q 'EXTENT invalid'; then : > "$d/empty$i"; else echo "decl design r$i = $ref"; fi; done
            i=0; for o in "${OPS[@]}"; do i=$((i+1)); echo "exec run f:f$i = d:1:0 ${o%|*}"; done
            echo "var hier_bool_run 1"
            i=0; for o in "${OPS[@]}"; do i=$((i+1)); echo "exec run h:h$i = d:1:0 ${o%|*}"; done
            echo "var hier_bool_run 0"
            i=0; for o in "${OPS[@]}"; do i=$((i+1))
                echo "exec run f:x$i = f:f$i ^ h:h$i"; echo "exec run f:nothing = f:x$i ASSERT_ZERO f:nothing"
                if [ -e "$d/empty$i" ]; then echo "exec run f:nothing = f:f$i ASSERT_ZERO f:nothing"
                else echo "exec run f:y$i = f:f$i ^ r$i:100:0"; echo "exec run f:nothing = f:y$i ASSERT_ZERO f:nothing"; fi
            done
            echo "end"
        } > "$d/ab.ctr"
        ( cd "$d" && "$EXE" ab.ctr 64 > mp.log 2> mp.err ) || { echo "FAIL MAGPARSER rc (see $d/mp.log)"; fail=$((fail+1)); }
        na=$(grep -c 'hierarchical boolean applied: op=\(DIM_\|POLY_\)' "$d/mp.log"); nf=$(grep -c 'ASSERT_ZERO fail' "$d/mp.log")
        echo "seed $s: MAGPARSER DIM_*/POLY_<pred> hier path $na/${#OPS[@]}, flat vs hier vs db_hierbool ASSERT_ZERO failures $nf"
        [ "$na" = "${#OPS[@]}" ] && [ "$nf" = 0 ] || fail=$((fail+1))
    else
        echo "SKIP MAGPARSER A/B ($EXE not found)"
    fi
done
if [ $fail -eq 0 ]; then echo "HIERDIM REGRESSION PASS"; rm -rf "$WORK"; else echo "HIERDIM REGRESSION FAIL ($fail) work=$WORK"; fi
exit $fail
