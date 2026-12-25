#!/usr/bin/env bash
# Review W5 (db infrastructure / build) regressions.
#
#   bash src/regress/review/w5/run.sh [MAGPARSER.exe] [WORKDIR]
#
# One PASS/FAIL line per test; exit status = number of failures.
#   magparser_bomb_*  MAGPARSER loading hostile OASIS files ends with a clean error (no abort, no
#                     std::terminate from a C++ exception crossing the C API), bounded memory
#   lossless_gds/oas  ldb_write_gdsii / ldb_write_oasis write the original bytes back (now from
#                     the file mapping, no heap/record copies)
#   klayout_argv      LDB_OASIS_KLAYOUT=1: a path with `$(...)` and quotes is not run by a shell
#   tmp_names         no predictable /tmp/ldb_kl_<pid>.rb or /tmp/ldb_kl_out.log is used
#   check_deps        tools/check_deps.py: DEPENDENCIES.txt has every `use` edge
#   version_mod       tools/gen_version_mod.sh rewrites version_mod.f90 only when it changes
#   regress_py        regress.py: occurrence-keyed digests, XFAIL, --strict
#   fuzz              src/db/regressions/fuzz/run_fuzz.sh (bombs + 120 mutations, ASan/UBSan)
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
# peak RSS: GNU time prints it with -f, BSD time (macOS) with -l and in bytes
if /usr/bin/time -f "MAXRSS_KB %M" true >/dev/null 2>&1; then TIME_RSS=(/usr/bin/time -f "MAXRSS_KB %M"); else TIME_RSS=(/usr/bin/time -l); fi
RSS_AWK='/MAXRSS_KB/{print $2} /maximum resident set size/{print int($1 / 1024)}'
now_ns() { if [ "$(uname -s)" = Darwin ]; then perl -MTime::HiRes=time -e 'printf "%d\n", time * 1e9'; else date +%s%N; fi; }   # BSD date has no %N
mtime() { stat -c %Y "$1" 2>/dev/null || stat -f %m "$1"; }   # GNU stat, then BSD stat
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$(cd "$HERE/../../.." && pwd)"
MP="${1:-$SRC/MAGPARSER.exe}"
WORK="${2:-${TMPDIR:-/tmp}/review_w5_$$}"
mkdir -p "$WORK"
WORK="$(cd "$WORK" && pwd)"
fails=0
res() { if [ "$1" -eq 0 ]; then echo "PASS $2"; else echo "FAIL $2 ${3:-}"; fails=$((fails + 1)); fi; }

# ---------------------------------------------------------------- inputs
python3 "$SRC/db/regressions/fuzz/mk_bombs.py" "$WORK/bombs" > /dev/null
make -s -C "$SRC/db" liblayoutdb.a db_oasis_selftest > "$WORK/db_build.log" 2>&1
"$SRC/db/db_oasis_selftest" "$WORK/seeds" > "$WORK/selftest.log" 2>&1
res $? "db_oasis_selftest ($(tail -1 "$WORK/selftest.log"))"
HARNESS="$WORK/harness"
g++ -O1 -std=c++17 -I"$SRC/db" "$SRC/db/regressions/fuzz/fuzz_harness.cpp" "$SRC/db/liblayoutdb.a" \
    $(make -s -C "$SRC/db" print-ldflags) -o "$HARNESS" > "$WORK/harness_build.log" 2>&1
res $? "build harness" "(see $WORK/harness_build.log)"

# ---------------------------------------------------------------- MAGPARSER on bombs
if [ -x "$MP" ]; then
    for b in cblock_big bomb_rect deep_ok; do
        f="$WORK/bombs/$b.oas"; [ "$b" = deep_ok ] && f="$WORK/bombs/cycle.oas"
        ctr="$WORK/$b.ctr"
        printf 'var temp_folder %s/\ndecl design A = %s\nflush\n' "$WORK" "$f" > "$ctr"
        out=$( (ulimit -v 8000000 2>/dev/null; cd "$WORK" && OMP_TARGET_OFFLOAD=DISABLED timeout 120 "${TIME_RSS[@]}" "$MP" "$ctr" 10) 2>&1 )
        rc=$?
        rss=$(echo "$out" | awk "$RSS_AWK")
        ok=0
        echo "$out" | grep -q "terminate called\|Aborted\|signal 6\|Segmentation" && ok=1
        { [ $rc -ge 124 ] && [ $rc -ne 128 ]; } && ok=1   # timeout, signal; 128 = ifx `error stop "message"`
        [ -n "$rss" ] && [ "$rss" -lt 2000000 ] || ok=1
        if [ "$b" != deep_ok ]; then echo "$out" | grep -q "OASIS parse error" || ok=1; fi
        res $ok "magparser_bomb_$b (rc=$rc rss=${rss:-?}KB)"
    done
else
    res 1 "magparser_bomb" "($MP not built)"
fi

# ---------------------------------------------------------------- lossless write-back
mkdir -p "$WORK/wb"
gds=$(ls "$WORK"/seeds/*.gds 2>/dev/null | head -1)
oas="$WORK/seeds/wr_strict.oas"
if [ -n "$gds" ] && [ -f "$oas" ]; then
    "$HARNESS" "$gds" 9 "$WORK/wb" > "$WORK/wb/gds.log" 2>&1
    head -c "$(wc -c < "$WORK/wb/fz_out.gds" | tr -d ' ')" "$gds" | cmp -s - "$WORK/wb/fz_out.gds"
    res $? "lossless_gds ($(basename "$gds"))"
    "$HARNESS" "$oas" 9 "$WORK/wb" > "$WORK/wb/oas.log" 2>&1
    cmp -s "$oas" "$WORK/wb/fz_out.oas"
    res $? "lossless_oas (wr_strict.oas)"
else
    res 1 "lossless write-back" "(no seed files: $WORK/selftest.log)"
fi

# ---------------------------------------------------------------- KLayout path: no shell
if command -v klayout > /dev/null 2>&1 || [ -n "${KLAYOUT_BIN:-}" ]; then
    mkdir -p "$WORK/kl"
    marker="$WORK/kl/PWNED"
    evil='a"$(touch PWNED)".oas'                  # a shell would create $WORK/kl/PWNED
    cp "$oas" "$WORK/kl/$evil"
    (cd "$WORK/kl" && LDB_OASIS_KLAYOUT=1 timeout 300 "$HARNESS" "$evil" 2 > run.log 2>&1)
    krc=$?
    [ ! -e "$marker" ] && [ $krc -eq 0 ]
    res $? "klayout_argv (file name passed as argv, not to a shell; rc=$krc)"
    ls /tmp/ldb_kl_out.log /tmp/ldb_kl_$$.rb > /dev/null 2>&1 && x=1 || x=0
    res $x "tmp_names (no fixed /tmp/ldb_kl_out.log)"
else
    echo "SKIP klayout_argv (klayout not installed)"
fi

# ---------------------------------------------------------------- build infrastructure
python3 "$SRC/tools/check_deps.py" "$SRC" > "$WORK/check_deps.log" 2>&1
res $? "check_deps ($(tail -1 "$WORK/check_deps.log"))"

mkdir -p "$WORK/vm"
(cd "$SRC" && sh tools/gen_version_mod.sh "$WORK/vm/version_mod.f90")
touch -d '2000-01-01' "$WORK/vm/version_mod.f90"
t1=$(mtime "$WORK/vm/version_mod.f90")
(cd "$SRC" && sh tools/gen_version_mod.sh "$WORK/vm/version_mod.f90")
t2=$(mtime "$WORK/vm/version_mod.f90")
[ "$t1" = "$t2" ] && grep -q "commit_hash = '" "$WORK/vm/version_mod.f90"
res $? "version_mod (unchanged content keeps the timestamp)"

python3 "$HERE/test_regress_py.py" > "$WORK/regress_py.log" 2>&1
res $? "regress_py (see $WORK/regress_py.log)"

# ---------------------------------------------------------------- fuzz / bombs (sanitizers)
bash "$SRC/db/regressions/fuzz/run_fuzz.sh" "$WORK/fuzz" "${W5_FUZZ_ITERS:-120}" > "$WORK/fuzz.log" 2>&1
res $? "fuzz ($(tail -1 "$WORK/fuzz.log"))"

echo "== review/w5: $fails failure(s); work dir $WORK"
exit $fails
