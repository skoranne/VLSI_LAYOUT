#!/usr/bin/env bash
# Hostile-input regression for the layout DB readers (src/db).
#
#   bash src/db/regressions/fuzz/run_fuzz.sh [WORKDIR] [ITERATIONS]
#
# 1. Builds fuzz_harness.cpp twice from the core sources (no nvCOMP): with AddressSanitizer +
#    UndefinedBehaviorSanitizer, and plain -O2 (for the memory measurements, which ASan's shadow
#    memory would distort).
#    The first also runs ../../test_stream_codecs.cpp (streamed shapes, coders, damaged bytes).
# 2. Crafted bombs (mk_bombs.py: repetition bomb, CBLOCK size bomb, deep and cyclic hierarchy,
#    int64 overflow, out-of-range layer, lying point-list count, duplicate cells, DAG explosion):
#    each must end with the expected outcome (clean error message / load / callback cap), within
#    20 s, under `ulimit -v` 3 GB with a peak RSS below 1 GB, and without a sanitizer report.
# 3. Mutation fuzzing (fuzz.py) of seed files written by db_oasis_selftest: ITERATIONS
#    (default 400) runs over two seeds; any sanitizer report, crash, abort or timeout fails.
# Exit status 0 = all pass. Prints one PASS/FAIL line per check.
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
# peak RSS: GNU time prints it with -f, BSD time (macOS) with -l and in bytes
if /usr/bin/time -f "MAXRSS_KB %M" true >/dev/null 2>&1; then TIME_RSS=(/usr/bin/time -f "MAXRSS_KB %M"); else TIME_RSS=(/usr/bin/time -l); fi
RSS_AWK='/MAXRSS_KB/{print $2} /maximum resident set size/{print int($1 / 1024)}'
now_ns() { if [ "$(uname -s)" = Darwin ]; then perl -MTime::HiRes=time -e 'printf "%d\n", time * 1e9'; else date +%s%N; fi; }   # BSD date has no %N
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DB="$(cd "$HERE/../.." && pwd)"
WORK="${1:-${TMPDIR:-/tmp}/ldb_fuzz_$$}"
ITERS="${2:-400}"
CXX="${CXX:-g++}"
mkdir -p "$WORK"
WORK="$(cd "$WORK" && pwd)"
fails=0
pass() { echo "PASS $*"; }
fail() { echo "FAIL $*"; fails=$((fails + 1)); }

# ---------------------------------------------------------------- build
SRCS=$(make -s -C "$DB" print-core-srcs)
build() {   # build <name> <flags...>
    local name="$1"; shift
    local od="$WORK/obj_$name"; mkdir -p "$od"
    local objs=()
    for s in $SRCS; do objs+=("$od/${s%.cpp}.o"); done
    # one source per sh -c, as arguments: BSD xargs limits an -I replacement to 255 bytes
    printf '%s\n' $SRCS | FUZZ_CC="$CXX $* -std=c++17 -DLAYOUTDB_USE_ZLIB" xargs -P 4 -n 1 sh -c \
        'o="$1/$(basename "$3" .cpp).o"; [ "$2/$3" -ot "$o" ] || $FUZZ_CC -I"$2" -c "$2/$3" -o "$o"' sh "$od" "$DB" \
        || return 1
    $CXX "$@" -std=c++17 -I"$DB" "$HERE/fuzz_harness.cpp" "${objs[@]}" -o "$WORK/harness_$name" -lz -pthread
}
if build asan -g -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize=alignment \
   && build plain -O2; then
    pass "build harness (asan+ubsan, plain)"
else
    fail "build harness"; echo "== $fails failure(s)"; exit 1
fi
# detect_stack_use_after_return=0: the fake stack makes deep hierarchy walks ~300x slower
export ASAN_OPTIONS="hard_rss_limit_mb=1500:detect_leaks=0:allocator_may_return_null=1:detect_stack_use_after_return=0"
export UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=0"

# ---------------------------------------------------------------- streamed shapes, coders of the disk blocks
$CXX -g -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize=alignment -std=c++17 -DLAYOUTDB_USE_ZLIB -I"$DB" \
    "$DB/test_stream_codecs.cpp" $(for s in $SRCS; do echo "$WORK/obj_asan/${s%.cpp}.o"; done) -o "$WORK/test_stream_codecs" -lz -pthread \
    && (cd "$WORK" && timeout 300 ./test_stream_codecs 11 12 > stream_codecs.log 2>&1) && ! grep -qE "runtime error|AddressSanitizer" "$WORK/stream_codecs.log" \
    && pass "streamed shapes and block coders ($(tail -1 "$WORK/stream_codecs.log"))" || { fail "test_stream_codecs"; tail -5 "$WORK/stream_codecs.log"; }

# ---------------------------------------------------------------- bombs
python3 "$HERE/mk_bombs.py" "$WORK/bombs" > "$WORK/bombs.list" || { fail "mk_bombs.py"; exit 1; }
# fixed inputs found by the fuzzer (checked in next to this script)
# (.bin, not .oas: *.oas is Git-LFS in this repository)
for s in "$HERE"/slow_*.bin; do [ -f "$s" ] && cp "$s" "$WORK/bombs/" && echo "$(basename "$s") fuzz-found" >> "$WORK/bombs.list"; done
# every bomb run under ASan must end within ASAN_LIMIT_S seconds (a 1 KB file is rejected in ms)
# macOS: starting a sanitized binary takes about 0.4 s by itself and now and then a few seconds
# (a different bomb each run), so the default limit is wider there
if [ "$(uname -s)" = Darwin ]; then ASAN_LIMIT_S="${ASAN_LIMIT_S:-6}"; else ASAN_LIMIT_S="${ASAN_LIMIT_S:-2}"; fi
# expected outcome per (file, mode): e = rc 1 with message, o = rc 0, c = rc 3 (cap), x = rc 0 or 1,
# y = rc 1 or 3 (rejected by LDB_MAX_FLAT, or the callback cap)
expect() {
    case "$1" in
    bomb_rect.oas|bomb_dim.oas|cblock_big.oas|ovf.oas|layer_big.oas|ptlist_count.oas|dup_cell.oas|dup_cell.gds) echo e ;;
    deep.oas) case "$2" in 1|4|5|6|8|10) echo e ;; 3) echo x ;; *) echo o ;; esac ;;
    cycle.oas) echo o ;;
    dag.oas) case "$2" in 1|5|6|10) echo y ;; *) echo o ;; esac ;;
    slow_1_56_m1.bin) case "$2" in 1|5|6|10) echo e ;; *) echo x ;; esac ;;   # 2^40-shape DAG
    *) echo x ;;
    esac
}
for f in $(cut -d' ' -f1 "$WORK/bombs.list"); do
    for mode in 0 1 2 3 4 5 6 8 10; do
        exp=$(expect "$f" "$mode")
        # plain build: bounded memory (ulimit -v 3 GB) and time; peak RSS from /usr/bin/time
        out=$( (ulimit -v 3000000 2>/dev/null; LDB_FUZZ_CAP=2000000 timeout 20 "${TIME_RSS[@]}" \
                "$WORK/harness_plain" "$WORK/bombs/$f" "$mode") 2>&1 )
        rc=$?
        rss=$(echo "$out" | awk "$RSS_AWK")
        msg=$(echo "$out" | grep -m1 '^ERR' | cut -c1-150)
        ok=1
        case "$exp" in
        e) [ $rc -eq 1 ] && [ -n "$msg" ] || ok=0 ;;
        o) [ $rc -eq 0 ] || ok=0 ;;
        c) [ $rc -eq 3 ] || ok=0 ;;
        y) [ $rc -eq 1 ] || [ $rc -eq 3 ] || ok=0 ;;
        x) [ $rc -eq 0 ] || [ $rc -eq 1 ] || ok=0 ;;
        esac
        [ -n "$rss" ] && [ "$rss" -lt 1048576 ] || ok=0
        # sanitized build: no report
        t0=$(now_ns)
        aout=$(LDB_FUZZ_CAP=200000 timeout 60 "$WORK/harness_asan" "$WORK/bombs/$f" "$mode" 2>&1)
        arc=$?
        ams=$(( ($(now_ns) - t0) / 1000000 ))
        if [ $ams -gt $(( ASAN_LIMIT_S * 1000 )) ]; then ok=0; msg="asan took ${ams} ms (limit ${ASAN_LIMIT_S} s) $msg"; fi
        if echo "$aout" | grep -q "AddressSanitizer\|runtime error\|terminate called"; then ok=0; msg="sanitizer: $(echo "$aout" | grep -m1 'AddressSanitizer\|runtime error\|terminate')"; fi
        case $arc in 0|1|3) ;; *) ok=0; msg="asan rc=$arc $msg" ;; esac
        if [ $ok -eq 1 ]; then pass "bomb $f mode $mode: rc=$rc rss=${rss}KB asan=${ams}ms ${msg}"
        else fail "bomb $f mode $mode: rc=$rc (expected $exp) rss=${rss:-?}KB ${msg}"; fi
    done
done

# ---------------------------------------------------------------- mutation fuzzing
mkdir -p "$WORK/seeds_full"
make -s -C "$DB" db_oasis_selftest > /dev/null 2>&1
if "$DB/db_oasis_selftest" "$WORK/seeds_full" > "$WORK/selftest.log" 2>&1; then
    mkdir -p "$WORK/seeds"
    find "$WORK/seeds_full" -maxdepth 1 \( -name '*.oas' -o -name '*.gds' \) -size -2M -exec cp {} "$WORK/seeds/" \;
    cp "$WORK/bombs/cycle.oas" "$WORK/bombs/dag.oas" "$WORK/seeds/"
    half=$(( (ITERS + 1) / 2 ))
    for seed in 1 2; do
        if python3 "$HERE/fuzz.py" "$WORK/harness_asan" "$WORK/seeds" "$WORK" "$seed" "$half" 20 > "$WORK/fuzz_$seed.log" 2>&1; then
            pass "fuzz seed $seed: $(tail -1 "$WORK/fuzz_$seed.log")"
        else
            fail "fuzz seed $seed: $(grep -m3 FINDING "$WORK/fuzz_$seed.log" | tr '\n' ' ') $(tail -1 "$WORK/fuzz_$seed.log")"
        fi
    done
else
    fail "db_oasis_selftest (seed generation), see $WORK/selftest.log"
fi

echo "== run_fuzz: $fails failure(s); work dir $WORK"
exit $fails
