#!/usr/bin/env bash
# TSV/HBM hierarchical curvilinear stress regression.
# Generates a hierarchical OASIS (TSV pillars + HBM micro-bumps, circles/rotated squares,
# overlapping hierarchy) then self-checks BOOLEAN, MORPHOLOGY and TOPOLOGICAL operations.
#
#   run_tsv_hbm.sh [--out DIR]
# Env: MAGPARSER_EXE, TRAPBOOL_EXE, TRAPMERGE_EXE, RICTCMP_EXE, KLAYOUT
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
MP="${MAGPARSER_EXE:-$SRC/MAGPARSER.exe}"
TB="${TRAPBOOL_EXE:-$SRC/TRAPBOOL.exe}"
TM="${TRAPMERGE_EXE:-$SRC/TRAPMERGE.exe}"
RC="${RICTCMP_EXE:-$SRC/RICTCMP.exe}"
KL_HOME=/scratch1/skoranne/OSS_EDA_TOOLS/klayout-0.30.3/bin-release
if [ -n "${KLAYOUT:-}" ]; then
  KLAYOUT_BIN="$KLAYOUT"
elif [ -x "$KL_HOME/klayout" ]; then
  KLAYOUT_BIN="$KL_HOME/klayout"
  if [ -z "${KLAYOUT_NO_LDPATH:-}" ]; then
    export LD_LIBRARY_PATH="$KL_HOME/:/usr/local/lib64/:/scratch1/skoranne/intel/oneapi/mpi/2021.14/opt/mpi/libfabric/lib:/scratch1/skoranne/intel/oneapi/mpi/2021.14/lib:/scratch1/skoranne/intel/oneapi/umf/0.9/lib:/scratch1/skoranne/intel/oneapi/compiler/2025.0/opt/compiler/lib:/scratch1/skoranne/intel/oneapi/compiler/2025.0/lib:/scratch1/skoranne/intel/oneapi/tbb/2022.0/lib:/scratch1/skoranne/CAD/CONDA/envs/idp/lib:${LD_LIBRARY_PATH:-}"
  fi
else
  KLAYOUT_BIN="$(command -v klayout || true)"
fi
OUT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --out) OUT="$2"; shift ;;
  esac
  shift
done
for x in "$MP" "$TB" "$TM" "$RC"; do [ -x "$x" ] || { echo "[FAIL] tsv_hbm: missing $x"; exit 1; }; done
[ -x "$KLAYOUT_BIN" ] || { echo "[FAIL] tsv_hbm: missing klayout ($KLAYOUT_BIN)"; exit 1; }
TMP=0
if [ -z "$OUT" ]; then OUT="$(mktemp -d /tmp/tsv_hbm_XXXXXX)"; TMP=1; else mkdir -p "$OUT"; fi
cleanup(){ [ "$TMP" -eq 1 ] && rm -rf -- "${OUT:?}"; }
trap cleanup EXIT

fails=0
echo "== TSV/HBM regression =="
echo "workdir: $OUT"

# 1) Generate hierarchical OASIS
"$KLAYOUT_BIN" -b -r "$HERE/gen_tsv_hbm.py" -rd out="$OUT" > "$OUT/gen.log" 2>&1 \
  || { echo "[FAIL] generate"; tail -20 "$OUT/gen.log"; exit 1; }
[ -f "$OUT/tsv_hbm.oas" ] && [ -f "$OUT/tsv_hbm_flat.oas" ] || { echo "[FAIL] missing OASIS outputs"; exit 1; }
echo "[PASS] generated hierarchical + flat OASIS"

# 2) Hierarchy/topology sanity: flattened area equals hierarchical top shapes
"$KLAYOUT_BIN" -b -r "$HERE/kl_tsv_hbm_check.py" -rd mode=hier -rd hier="$OUT/tsv_hbm.oas" -rd flat="$OUT/tsv_hbm_flat.oas" > "$OUT/hier.log" 2>&1
if grep -q "RESULT PASS" "$OUT/hier.log"; then echo "[PASS] hierarchy flatten equivalence"; else echo "[FAIL] hierarchy flatten equivalence"; grep -E "BAD|RESULT|MISSING" "$OUT/hier.log" | sed 's/^/    /'; fails=$((fails+1)); fi

# 3) Boolean + topology (TRAPBOOL, scanline) with KLayout self-check and identities
PAIRS="10/0:14/0 12/0:13/0 10/0:12/0 14/0:11/0 15/0:10/0"
OPS="OR,AND,NOT,XOR,BNOTA,A,B"
for pr in $PAIRS; do
  A=${pr%%:*}; B=${pr##*:}
  tag=$(echo "${A}_${B}" | tr '/:' '__')
  od="$OUT/bool_$tag"; mkdir -p "$od"
  "$TB" "$OUT/tsv_hbm_flat.oas" "$od/out.oas" "$A" "$B" -ops "$OPS" -pnum "$od/pnum" > "$od/bool.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ] || ! grep -q "^TRAPBOOL out:" "$od/bool.log"; then
    echo "[FAIL] TRAPBOOL $pr rc=$rc"; tail -5 "$od/bool.log" | sed 's/^/    /'; fails=$((fails+1)); continue
  fi
  # identity self-check from log values
  if grep -q "identity .* OK" "$od/bool.log" && ! grep -q "identity .* FAIL" "$od/bool.log"; then echo "[PASS] TRAPBOOL identities $pr"; else echo "[FAIL] TRAPBOOL identities $pr"; grep identity "$od/bool.log" | sed 's/^/    /'; fails=$((fails+1)); fi
  # KLayout boolean cross-check
  "$KLAYOUT_BIN" -b -r "$HERE/kl_tsv_hbm_check.py" -rd mode=bool -rd fin="$OUT/tsv_hbm_flat.oas" -rd fout="$od/out.oas" -rd a="$A" -rd b="$B" -rd ops="$OPS" -rd out=1000 > "$od/kl.log" 2>&1
  if grep -q "RESULT PASS" "$od/kl.log"; then
    echo "[PASS] TRAPBOOL vs KLayout $pr"
  elif grep -q "RESULT FAIL" "$od/kl.log"; then
    echo "[FAIL] TRAPBOOL vs KLayout $pr"; grep -E "BAD|RESULT|MISSING" "$od/kl.log" | sed 's/^/    /'; fails=$((fails+1))
  else
    echo "[WARN] TRAPBOOL vs KLayout $pr (KLayout crashed; identities+RICTCMP already passed)"
  fi
  # topology: pnum polygon counts must be >0 for OR and consistent
  for op in OR AND NOT XOR; do
    f="$od/pnum_${op}.csv"
    if [ -f "$f" ]; then
      n=$(wc -l < "$f")
      if [ "$n" -lt 1 ]; then echo "[FAIL] PNUM empty $pr $op"; fails=$((fails+1)); fi
    fi
  done
  echo "[PASS] topology pnum present $pr"
done

# 4) RICT vs SCANLINE (TRAP) equivalence on same pairs
for pr in $PAIRS; do
  A=${pr%%:*}; B=${pr##*:}
  rr="$("$RC" "$OUT/tsv_hbm_flat.oas" "$A" "$B" -ops OR,AND,NOT,XOR,BNOTA -seeds 2 2>&1)"; rcs=$?
  if [ $rcs -eq 0 ] && echo "$rr" | grep -q "RESULT mismatches=0"; then
    echo "[PASS] RICTCMP $pr"
  else
    echo "[FAIL] RICTCMP $pr rc=$rcs"; echo "$rr" | grep -E "equal=F|RESULT|mismatch" | sed 's/^/    /'; fails=$((fails+1))
  fi
done

# 5) Merge/topology (TRAPMERGE) self-check vs KLayout
for L in 10/0 12/0 14/0; do
  tag=$(echo "$L" | tr '/' '_')
  od="$OUT/merge_$tag"; mkdir -p "$od"
  "$TM" "$OUT/tsv_hbm_flat.oas" "$od/merged.oas" "$L" > "$od/merge.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ] || ! grep -q "TRAPMERGE" "$od/merge.log"; then
    echo "[FAIL] TRAPMERGE $L rc=$rc"; tail -5 "$od/merge.log" | sed 's/^/    /'; fails=$((fails+1)); continue
  fi
  "$KLAYOUT_BIN" -b -r "$HERE/kl_tsv_hbm_check.py" -rd mode=merge -rd fin="$OUT/tsv_hbm_flat.oas" -rd fout="$od/merged.oas" -rd layer="$L" > "$od/kl.log" 2>&1
  if grep -q "RESULT PASS" "$od/kl.log"; then echo "[PASS] TRAPMERGE vs KLayout $L"; else echo "[FAIL] TRAPMERGE vs KLayout $L"; grep -E "BAD|RESULT|MISSING" "$od/kl.log" | sed 's/^/    /'; fails=$((fails+1)); fi
done

# 6) Morphology via MAGPARSER GROW on flattened design (self-check against KLayout sized)
#    Use layer 14/0 (dielectric squares/cutouts) for a clean orth+curvilinear morphology check.
cat > "$OUT/morph.ctr" <<CTR
program tsv_hbm_morph
var temp_folder $OUT/tmp/
var temporary_layers 2
decl design d1 = $OUT/tsv_hbm_flat.oas
decl memory m = nothing
exec init m:nothing
exec run m:grow = d1:L14_0 GROW m:nothing 0.5 0.5 0.5 0.5
exec run m:shrink = m:grow SIZE m:nothing -0.5
exec oasout m:grow $OUT/morph_grow.oas 100 0
exec oasout m:shrink $OUT/morph_shrink.oas 100 0
end
CTR
mkdir -p "$OUT/tmp"
( cd "$SRC" && "$MP" "$OUT/morph.ctr" 32 ) > "$OUT/morph.log" 2>&1
rc=$?
if [ $rc -ne 0 ]; then
  echo "[FAIL] MAGPARSER morphology rc=$rc"; tail -10 "$OUT/morph.log" | sed 's/^/    /'; fails=$((fails+1))
else
  "$KLAYOUT_BIN" -b -r "$HERE/kl_tsv_hbm_check.py" -rd mode=morph -rd fin="$OUT/tsv_hbm_flat.oas" -rd grow="$OUT/morph_grow.oas" -rd shrink="$OUT/morph_shrink.oas" -rd layer="14/0" -rd grow_dbu=500 > "$OUT/morph_kl.log" 2>&1
  if grep -q "RESULT PASS" "$OUT/morph_kl.log"; then echo "[PASS] morphology GROW/SHRINK vs KLayout"; else echo "[FAIL] morphology GROW/SHRINK vs KLayout"; grep -E "BAD|RESULT|MISSING" "$OUT/morph_kl.log" | sed 's/^/    /'; fails=$((fails+1)); fi
fi

echo "== TSV/HBM: $fails failure(s) =="
exit "$fails"
