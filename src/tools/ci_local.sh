#!/usr/bin/env bash
# The CI job (.github/workflows/ci.yml) as a local script: x86_64/aarch64 Linux, GNU toolchain,
# no GPU, no external design data.
#
#   bash src/tools/ci_local.sh [WORKDIR]
#
# 1. src/db (NVCOMP=0): liblayoutdb + tools, and db_oasis_selftest
# 2. MAGPARSER.exe with Makefile.gfortran (serial build: DEPENDENCIES.txt order)
# 3. make -f Makefile.gfortran check-nodata: tools/check_deps.py, the self-checking unit
#    tests (built and run), the db fuzz/bomb regression (ASan/UBSan)
# 4. src/regress/review/*/run.sh with the gfortran MAGPARSER.exe
#
# Variables: BOOST_DIR (default /usr/include), FC (gfortran), JOBS (4), CHECK_FUZZ_ITERS (300).
# Exit status: number of failed steps.
set -u
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="${1:-${TMPDIR:-/tmp}/magparser_ci_$$}"
mkdir -p "$WORK"
export BOOST_DIR="${BOOST_DIR:-/usr/include}"
export FC="${FC:-gfortran}"
JOBS="${JOBS:-4}"
fails=0
step() {   # step <name> <command...>
    local name="$1"; shift
    echo "=== $name"
    if "$@" > "$WORK/$name.log" 2>&1; then echo "PASS $name"
    else echo "FAIL $name (log $WORK/$name.log)"; tail -20 "$WORK/$name.log"; fails=$((fails + 1)); fi
}
cd "$SRC" || exit 1
step db_build make -C db -j"$JOBS" all NVCOMP=0
step db_selftest db/db_oasis_selftest "$WORK/selftest"
# Fortran: parallel passes until the .mod order settles, then a serial pass decides.
build_fortran() {
    for _ in 1 2 3; do make -k -j"$JOBS" -f Makefile.gfortran MAGPARSER.exe NVCOMP=0 > /dev/null 2>&1 && break; done
    make -f Makefile.gfortran MAGPARSER.exe NVCOMP=0
}
step magparser_gfortran build_fortran
step make_check_nodata make -f Makefile.gfortran check-nodata NVCOMP=0 CHECK_TMP="$WORK/check" \
     CHECK_FUZZ_ITERS="${CHECK_FUZZ_ITERS:-300}"
review() {
    local f=0
    for r in regress/review/*/run.sh; do
        [ -f "$r" ] || continue
        if bash "$r" "$SRC/MAGPARSER.exe"; then echo "PASS $r"; else echo "FAIL $r"; f=$((f + 1)); fi
    done
    return $f
}
step review_regressions review
echo "== ci_local: $fails failed step(s); logs in $WORK"
exit $fails
