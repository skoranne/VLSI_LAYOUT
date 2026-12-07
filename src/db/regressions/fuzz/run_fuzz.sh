#!/usr/bin/env bash
# Hostile-input regression for the layout DB readers (src/db).
#
#   bash src/db/regressions/fuzz/run_fuzz.sh [WORKDIR] [ITERATIONS]
#
# 1. Builds fuzz_harness.cpp twice from the core sources (no nvCOMP): with AddressSanitizer +
#    UndefinedBehaviorSanitizer, and plain -O2 (for the memory measurements, which ASan's shadow
#    memory would distort).
# 2. Crafted bombs (mk_bombs.py: repetition bomb, CBLOCK size bomb, deep and cyclic hierarchy,
#    int64 overflow, out-of-range layer, lying point-list count, duplicate cells, DAG explosion):
#    each must end with the expected outcome (clean error message / load / callback cap), within
#    20 s, under `ulimit -v` 3 GB with a peak RSS below 1 GB, and without a sanitizer report.
# 3. Mutation fuzzing (fuzz.py) of seed files written by db_oasis_selftest: ITERATIONS
#    (default 400) runs over two seeds; any sanitizer report, crash, abort or timeout fails.
# Exit status 0 = all pass. Prints one PASS/FAIL line per check.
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
    printf '%s\n' $SRCS | xargs -P 4 -I{} sh -c \
        "o=\"$od/\$(basename {} .cpp).o\"; [ \"$DB/{}\" -ot \"\$o\" ] || $CXX $* -std=c++17 -I\"$DB\" -DLAYOUTDB_USE_ZLIB -c \"$DB/{}\" -o \"\$o\"" \
        || return 1
    $CXX "$@" -std=c++17 -I"$DB" "$HERE/fuzz_harness.cpp" "${objs[@]}" -o "$WORK/harness_$name" -lz -pthread
}
if build asan -g -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize=alignment \
   && build plain -O2; then
    pass "build harness (asan+ubsan, plain)"
else
    fail "build harness"; echo "== $fails failure(s)"; exit 1
fi
export ASAN_OPTIONS="hard_rss_limit_mb=1500:detect_leaks=0:allocator_may_return_null=1"
export UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=0"

# ---------------------------------------------------------------- bombs
python3 "$HERE/mk_bombs.py" "$WORK/bombs" > "$WORK/bombs.list" || { fail "mk_bombs.py"; exit 1; }
# expected outcome per (file, mode): e = rc 1 with message, o = rc 0, c = rc 3 (cap), x = rc 0 or 1
expect() {
    case "$1" in
    bomb_rect.oas|bomb_dim.oas|cblock_big.oas|ovf.oas|layer_big.oas|ptlist_count.oas|dup_cell.oas|dup_cell.gds) echo e ;;
    deep.oas) case "$2" in 1|4|5|6|8) echo e ;; 3) echo x ;; *) echo o ;; esac ;;
    cycle.oas) echo o ;;
    dag.oas) case "$2" in 1|5|6) echo c ;; *) echo o ;; esac ;;
    esac
}
for f in $(cut -d' ' -f1 "$WORK/bombs.list"); do
    for mode in 0 1 2 3 4 5 6 8; do
        exp=$(expect "$f" "$mode")
        # plain build: bounded memory (ulimit -v 3 GB) and time; peak RSS from /usr/bin/time
        out=$( (ulimit -v 3000000; LDB_FUZZ_CAP=2000000 timeout 20 /usr/bin/time -f "MAXRSS_KB %M" \
                "$WORK/harness_plain" "$WORK/bombs/$f" "$mode") 2>&1 )
        rc=$?
        rss=$(echo "$out" | awk '/MAXRSS_KB/{print $2}')
        msg=$(echo "$out" | grep -m1 '^ERR' | cut -c1-150)
        ok=1
        case "$exp" in
        e) [ $rc -eq 1 ] && [ -n "$msg" ] || ok=0 ;;
        o) [ $rc -eq 0 ] || ok=0 ;;
        c) [ $rc -eq 3 ] || ok=0 ;;
        x) [ $rc -eq 0 ] || [ $rc -eq 1 ] || ok=0 ;;
        esac
        [ -n "$rss" ] && [ "$rss" -lt 1048576 ] || ok=0
        # sanitized build: no report
        aout=$(LDB_FUZZ_CAP=200000 timeout 60 "$WORK/harness_asan" "$WORK/bombs/$f" "$mode" 2>&1)
        arc=$?
        if echo "$aout" | grep -q "AddressSanitizer\|runtime error\|terminate called"; then ok=0; msg="sanitizer: $(echo "$aout" | grep -m1 'AddressSanitizer\|runtime error\|terminate')"; fi
        case $arc in 0|1|3) ;; *) ok=0; msg="asan rc=$arc $msg" ;; esac
        if [ $ok -eq 1 ]; then pass "bomb $f mode $mode: rc=$rc rss=${rss}KB ${msg}"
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
