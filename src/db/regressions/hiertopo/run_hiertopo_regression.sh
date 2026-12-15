#!/bin/bash
# Hierarchical POLYGON / EDGE topological selectors: A/B regression, FLAT vs HIERARCHICAL.
#   run_hiertopo_regression.sh [n_dags] [seed]
# 1. test_hier_topo: flat selector vs pixel oracle, decomposition independence, D4 x Z^2
#    equivariance, and hierarchical vs flat on random nested/deep/arrayed DAGs.
# 2. For each KLayout-generated design (mk_hiertopo_case.py, several seeds) and every selector:
#    db_hierbool --verify (hierarchical result flattened == flat exact result), then
#    kl_hiertopo_check.py (independent KLayout reference: XOR 0, equal polygon counts).
# Needs: make -C src/db db_hierbool test_hier_topo; klayout with Python on PATH (or $KLAYOUT).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
DB="$(cd "$HERE/../.." && pwd)"
KL="${KLAYOUT:-klayout}"
N="${1:-40}"; SEED="${2:-7}"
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
done
if [ $fail -eq 0 ]; then echo "HIERTOPO REGRESSION PASS"; rm -rf "$WORK"; else echo "HIERTOPO REGRESSION FAIL ($fail) work=$WORK"; fi
exit $fail
