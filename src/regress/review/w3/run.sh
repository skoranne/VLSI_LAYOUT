#!/bin/bash
# w3 review regressions (box engine: aliasing, single-layer AND, R-tree DFS, offload policy,
# int32 overflow, Boost.Polygon errors, box predicates). See docs/review/resolution_w3.md.
#
#   bash run.sh [path/to/MAGPARSER.exe]      (default ../../../MAGPARSER.exe)
#
# Prints one PASS/FAIL line per test; exit status = number of failures (0 = all pass).
# The unit-test executables (test_box_predicates.exe, test_w3_units.exe) are built next to
# MAGPARSER.exe with the platform makefile if they are missing.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXE="${1:-$HERE/../../../MAGPARSER.exe}"
EXE="$(cd "$(dirname "$EXE")" && pwd)/$(basename "$EXE")"
BIN_DIR="$(dirname "$EXE")"
SRC_DIR="$(cd "$HERE/../../.." && pwd)"
ROOT_DIR="$(cd "$SRC_DIR/.." && pwd)"
WORK="$(mktemp -d /tmp/w3_review.XXXXXX)"
mkdir -p "$WORK/tmp"
export W3_DIR="$HERE" W3_WORK="$WORK" W3_ROOT="$ROOT_DIR"
fails=0

report() {   # report <name> <ok:0|1> [detail]
    if [ "$2" = 0 ]; then echo "PASS $1"; else echo "FAIL $1 ${3:-}"; fails=$((fails+1)); fi
}

run_ctr() {  # run_ctr <ctr> <log> [env...] ; returns MAGPARSER's exit status
    local ctr="$1" log="$2"; shift 2
    ( cd "$WORK" && env MAGPARSER_LAYER_DIGEST=1 "$@" "$EXE" "$HERE/$ctr" 64 > "$log" 2>&1 )
}

if [ ! -x "$EXE" ]; then echo "FAIL setup: no executable $EXE"; exit 1; fi

# --- unit executables ------------------------------------------------------------------------
MK=Makefile.ifx
[ "$(uname -m)" = "aarch64" ] && MK=Makefile.nvf
[ "$(uname -s)" = "Darwin" ] && MK=Makefile.mac
for t in test_box_predicates test_w3_units; do
    if [ ! -x "$BIN_DIR/$t.exe" ]; then
        make -C "$SRC_DIR" -f "$MK" "$t.exe" > "$WORK/build_$t.log" 2>&1
        [ -x "$SRC_DIR/$t.exe" ] && [ "$SRC_DIR" != "$BIN_DIR" ] && cp "$SRC_DIR/$t.exe" "$BIN_DIR/"
    fi
    if [ -x "$BIN_DIR/$t.exe" ]; then
        ( cd "$WORK" && "$BIN_DIR/$t.exe" > "$WORK/$t.log" 2>&1 )
        rc=$?
        report "$t" $rc "(see $WORK/$t.log)"
    else
        report "$t" 1 "(build failed, see $WORK/build_$t.log)"
    fi
done

# --- in-place operations ---------------------------------------------------------------------
run_ctr alias.ctr "$WORK/alias.log"
rc=$?
report alias_inplace_ops $rc "(rc=$rc, see $WORK/alias.log)"

# --- single-layer AND keyword ----------------------------------------------------------------
run_ctr single_and.ctr "$WORK/single_and.log"
rc=$?
report single_and_disjoint_layer $rc "(rc=$rc)"

run_ctr single_and_merged.ctr "$WORK/single_and_merged.log"
rc=$?
if [ $rc -ne 0 ] && grep -aq "ERROR: single-layer AND" "$WORK/single_and_merged.log"; then ok=0; else ok=1; fi
report single_and_merged_layer_fails_loudly $ok "(rc=$rc; expected rc != 0 and an ERROR line)"

# --- Boost.Polygon failure -------------------------------------------------------------------
run_ctr boost_fail.ctr "$WORK/boost_fail.log" MAGPARSER_BOOST_FAIL=1
rc=$?
if [ $rc -ne 0 ] && grep -aq "Boost.Polygon failed" "$WORK/boost_fail.log" \
   && ! grep -aq "terminate called" "$WORK/boost_fail.log"; then ok=0; else ok=1; fi
report boost_failure_reported $ok "(rc=$rc; expected rc != 0, 'Boost.Polygon failed', no std::terminate)"
run_ctr boost_fail.ctr "$WORK/boost_ok.log"
rc=$?
report boost_no_failure_without_hook $rc "(rc=$rc)"

# --- CPU vs GPU ------------------------------------------------------------------------------
run_ctr cpugpu.ctr "$WORK/cpu.log" OMP_TARGET_OFFLOAD=DISABLED
rc1=$?
run_ctr cpugpu.ctr "$WORK/gpu.log" OMP_TARGET_OFFLOAD=MANDATORY
rc2=$?
grep -a '^LAYER_DIGEST' "$WORK/cpu.log" > "$WORK/cpu.dig"
grep -a '^LAYER_DIGEST' "$WORK/gpu.log" > "$WORK/gpu.dig"
if [ $rc1 -eq 0 ] && [ $rc2 -eq 0 ] && [ -s "$WORK/cpu.dig" ] && cmp -s "$WORK/cpu.dig" "$WORK/gpu.dig"; then ok=0; else ok=1; fi
report cpu_gpu_digests_equal $ok "(rc=$rc1/$rc2; diff $WORK/cpu.dig $WORK/gpu.dig)"
if [ "$MK" != Makefile.nvf ]; then
    echo "SKIP cpu_mode_logs_cpu_path (a CPU-only build has no offload policy to log)"
else
    grep -aq "GPU offload off: box kernels take the CPU path" "$WORK/cpu.log"; report cpu_mode_logs_cpu_path $?
fi

echo "w3: $fails failure(s); logs in $WORK"
exit $fails
