#!/bin/bash
# Hierarchical POLYGON / EDGE topological selectors: A/B regression, FLAT vs HIERARCHICAL.
#   run_hiertopo_regression.sh [n_dags] [seed]
# 1. test_hier_topo: flat selector vs pixel oracle, decomposition independence, D4 x Z^2
#    equivariance, and hierarchical vs flat on random nested/deep/arrayed DAGs.
# 2. For each KLayout-generated design (mk_hiertopo_case.py, several seeds) and every selector:
#    db_hierbool --verify (hierarchical result flattened == flat exact result), then
#    kl_hiertopo_check.py (independent KLayout reference: XOR 0, equal polygon counts).
# 3. MAGPARSER CTR A/B, three ways per op: flat `POLY_<op>` (var hier_bool_run 0) vs hierarchical
#    `POLY_<op>` (var hier_bool_run 1, must take the hierarchical path) vs the db_hierbool result
#    of step 2; XOR + ASSERT_ZERO.
#   run_hiertopo_regression.sh [n_dags] [seed] [MAGPARSER.exe]
# Needs: make -C src/db db_hierbool test_hier_topo; klayout with Python on PATH (or $KLAYOUT).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DB="$(cd "$HERE/../.." && pwd)"
KL="${KLAYOUT:-klayout}"
N="${1:-40}"; SEED="${2:-7}"; EXE="${3:-$DB/../MAGPARSER.exe}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/hiertopo.XXXXXX")"
fail=0
"$DB/test_hier_topo" "$N" "$SEED" > "$WORK/unit.log" 2>&1 || { echo "FAIL test_hier_topo (see $WORK/unit.log)"; fail=$((fail+1)); }
tail -1 "$WORK/unit.log"
OPS="INTERACT NOT_INTERACT INSIDE NOT_INSIDE COVEREDBY OUTSIDE NOT_OUTSIDE MEET CUT CONTAINS NOT_CONTAINS
     COVERS EQUAL NOT_EQUAL OVERLAPS NOT_OVERLAPS TOUCH NOT_TOUCH DISJOINT
     INSIDE_EDGE NOT_INSIDE_EDGE OUTSIDE_EDGE NOT_OUTSIDE_EDGE COINCIDENT_INSIDE_EDGE COINCIDENT_OUTSIDE_EDGE"
for s in 7 11 23; do
    d="$WORK/s$s"; mkdir -p "$d"
    "$KL" -b -r "$HERE/mk_hiertopo_case.py" -rd out="$d/case.oas" -rd seed=$s > /dev/null 2>&1 \
        || { echo "FAIL generate seed $s"; fail=$((fail+1)); continue; }
    nv=0
    for op in $OPS; do
        if "$DB/db_hierbool" --verify "$d/case.oas" "$d/o_$op.oas" "$op" 1:0 2:0 100:0 > "$d/$op.log" 2>&1 \
           && grep -q 'verify OK: 1/1' "$d/$op.log"; then nv=$((nv+1))
        else echo "FAIL seed $s $op flat-vs-hier (see $d/$op.log)"; fail=$((fail+1)); fi
    done
    echo "seed $s: flat-vs-hier verify OK for $nv ops"
    "$KL" -b -r "$HERE/kl_hiertopo_check.py" -rd inp="$d/case.oas" -rd dir="$d" > "$d/kl.log" 2>&1
    tail -1 "$d/kl.log"
    grep -q 'KLCHECK RESULT PASS' "$d/kl.log" || { grep MISMATCH "$d/kl.log"; fail=$((fail+1)); }
    if [ -x "$EXE" ]; then
        mkdir -p "$d/tmp"
        {
            echo "program polytopo_ab"; echo "var temp_folder $d/tmp/"; echo "var abort_on_assert_zero 1"
            echo "decl design d = $d/case.oas"; echo "decl memory f = nothing"; echo "decl memory h = nothing"
            echo "var execution flat"   # flat reference (hierarchical is the default)
            i=0; for op in $OPS; do i=$((i+1)); echo "decl design r$i = $d/o_$op.oas"; done
            i=0; for op in $OPS; do i=$((i+1)); echo "exec run f:f$i = d:1:0 POLY_$op d:2:0"; done
            echo "var hier_bool_run 1"
            i=0; for op in $OPS; do i=$((i+1)); echo "exec run h:h$i = d:1:0 POLY_$op d:2:0"; done
            echo "var hier_bool_run 0"
            i=0; for op in $OPS; do i=$((i+1))
                echo "exec run f:x$i = f:f$i ^ h:h$i"; echo "exec run f:nothing = f:x$i ASSERT_ZERO f:nothing"
                echo "exec run f:y$i = f:f$i ^ r$i:100:0"; echo "exec run f:nothing = f:y$i ASSERT_ZERO f:nothing"
            done
            echo "end"
        } > "$d/ab.ctr"
        ( cd "$d" && "$EXE" ab.ctr 64 > mp.log 2> mp.err ) || { echo "FAIL MAGPARSER rc (see $d/mp.log)"; fail=$((fail+1)); }
        na=$(grep -c 'hierarchical boolean applied: op=POLY_' "$d/mp.log"); nf=$(grep -c 'ASSERT_ZERO fail' "$d/mp.log")
        echo "seed $s: MAGPARSER POLY_* hier path $na/25, flat vs hier vs db_hierbool ASSERT_ZERO failures $nf"
        [ "$na" = 25 ] && [ "$nf" = 0 ] || fail=$((fail+1))
    else
        echo "SKIP MAGPARSER A/B ($EXE not found)"
    fi
done
if [ $fail -eq 0 ]; then echo "HIERTOPO REGRESSION PASS"; rm -rf "$WORK"; else echo "HIERTOPO REGRESSION FAIL ($fail) work=$WORK"; fi
exit $fail
