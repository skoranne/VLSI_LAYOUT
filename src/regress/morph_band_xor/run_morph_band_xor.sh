#!/usr/bin/env bash
# End-to-end MAGPARSER CTR regression for the morphological band-render XOR identity:
#   ((GROW X BY a) - (SHRINK X BY a)) XOR RENDER_BAND(dX, a) == 0
# Explicitly disables CTR TRS/DAG optimization (var trs_enable 0; var trs_rules none).
# Usage: ./run_morph_band_xor.sh [MAGPARSER.exe] [workdir]
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
EXE="${1:-$SRC/MAGPARSER.exe}"
WORK="${2:-/tmp/morph_band_xor_$$}"

mkdir -p "$WORK/tmp"
GEN="$WORK/gen_morph_band_xor"

echo "Building OASIS generator..."
if [ ! -f "$SRC/db/liblayoutdb.a" ]; then
    make -C "$SRC/db" liblayoutdb.a
fi
CXX="${CXX:-c++}"
"$CXX" -O2 -std=c++17 -I"$SRC/db" "$HERE/gen_morph_band_xor.cpp" "$SRC/db/liblayoutdb.a" -lz -lpthread -o "$GEN"

OASFILE="$WORK/morph_band_xor.oas"
"$GEN" "$OASFILE"

export WORKDIR="$WORK"
export OASFILE="$OASFILE"
LOG="$WORK/magparser.log"

echo "Running $EXE on morph_band_xor.ctr (DAG/TRS optimizer disabled)..."
"$EXE" "$HERE/morph_band_xor.ctr" 64 > "$LOG" 2>&1

# 1. Confirm TRS/DAG optimizer did not rewrite/elide any operations
if grep -qiE 'TRS:.*rewrit|TRS:.*elid|TRS:.*eliminat' "$LOG"; then
    echo "FAIL: TRS/DAG optimizer rewrote or elided operations despite var trs_enable 0!"
    grep -i 'TRS:' "$LOG"
    exit 1
fi

# 2. Confirm no ASSERT_ZERO / ASSERT_THIN / ERROR failures
if grep -qE 'ASSERT_ZERO fail|ASSERT_THIN fail|^ERROR:' "$LOG"; then
    echo "FAIL: assertion or error in MAGPARSER output:"
    grep -E 'ASSERT_ZERO fail|ASSERT_THIN fail|^ERROR:' "$LOG"
    exit 1
fi

# 3. Parse exec measure areas and enforce exact 0 on rectilinear + tight relative bound on curved cases
python3 - "$LOG" <<'PY'
import re, sys

log = open(sys.argv[1]).read()
# Match lines produced by exec measure: capture layer name and area
# Formats in MAGPARSER measure output:
#   MEASURE m:MTL_sh1 ... area=...   or   m:sh1 ...
areas = {}
for m in re.finditer(r'measure\s+m:(\w+).*?area[=:\s]+([0-9eE.+-]+)', log, re.I):
    areas[m.group(1).lower()] = float(m.group(2))
# Fallback: look for table lines like "m:sh1 ..." or "MTL_sh1 ..."
if not areas:
    for ln in log.splitlines():
        m = re.search(r'\b(?:m:|MTL_)(sh[1-5]|x[1-5])\b', ln, re.I)
        if m:
            nm = m.group(1).lower()
            nums = re.findall(r'area\s*[=:]\s*([0-9eE.+-]+)', ln, re.I)
            if nums:
                areas[nm] = float(nums[0])

print("Measured areas:", areas)
for idx, (label, max_rel) in [
    (1, ("rect_lshape_comb", 0.0)),
    (2, ("rot30_square", 5e-4)),
    (3, ("persian_rose_5petal", 5e-4)),
    (4, ("persian_rose_8petal_deep", 5e-4)),
    (5, ("persian_rose_6petal_hole", 5e-4)),
]:
    sh = areas.get(f"sh{idx}")
    xr = areas.get(f"x{idx}")
    if sh is None or xr is None:
        print(f"FAIL: missing measure output for case {idx} ({label}); check log {sys.argv[1]}")
        sys.exit(1)
    if sh <= 0.0:
        print(f"FAIL: case {idx} ({label}) shell area is non-positive ({sh})")
        sys.exit(1)
    rel = xr / sh
    print(f"  Case {idx} ({label}): shell_area={sh:.6f}, xor_area={xr:.6f}, rel={rel:.3e} (limit {max_rel:.3e})")
    if rel > max_rel:
        print(f"FAIL: case {idx} ({label}) relative XOR area {rel:.3e} > {max_rel:.3e}")
        sys.exit(1)

print("PASS: all 5 morphology / render-band / XOR identity cases passed!")
PY
