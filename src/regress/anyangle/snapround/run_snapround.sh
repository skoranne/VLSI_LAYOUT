#!/usr/bin/env bash
# Snap-rounding validation (see README.md): exact equality with the Hershberger reference plus
# the Guibas-Marimont properties P1-P6. --quick: deterministic cases + 300 fuzz cases;
# default: + 10000 fuzz cases. Exit status = number of failing cases (0 = pass).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
EXE="${TRAPFIG_EXE:-$HERE/../../../TRAPFIG.exe}"
if [ ! -x "$EXE" ]; then
  echo "[FAIL] snapround: $EXE not built (make -f Makefile.nvf TRAPFIG.exe)"; exit 1
fi
N=10000
[ "${1:-}" = "--quick" ] && N=300
python3 "$HERE/sr_check.py" --exe "$EXE" --fuzz "$N" --jobs "${SR_JOBS:-8}" | sed 's/^FAIL /[FAIL] /'
exit "${PIPESTATUS[0]}"
