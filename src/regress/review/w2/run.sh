#!/bin/bash
# W2 ("storage") review regressions. usage: run.sh [MAGPARSER.exe]   exit 0 = all pass
# The unit programs are taken from the MAGPARSER directory; build them first with
#   make -f Makefile.nvf test_compact_roundtrip.exe test_spill_format.exe test_clw_fuzz.exe
# (Makefile.ifx has the same targets).
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
here="$(cd "$(dirname "$0")" && pwd)"
if [ -n "$1" ]; then mp="$(realpath "$1")"; else mp="$(realpath "$here/../../../MAGPARSER.exe")"; fi
bindir="$(dirname "$mp")"
work="$(mktemp -d "${TMPDIR:-/tmp}/w2_review.XXXXXX")"
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
fails=0

result() {   # name rc log
  if [ "$2" -eq 0 ]; then
    echo "PASS $1"
  else
    echo "FAIL $1 (rc=$2, log $3)"; tail -5 "$3" | sed 's/^/    /'
    fails=$((fails + 1))
  fi
}

for t in test_compact_roundtrip test_spill_format test_clw_fuzz; do
  log="$work/$t.log"
  if [ ! -x "$bindir/$t.exe" ]; then
    echo "missing $bindir/$t.exe" > "$log"; result "$t" 99 "$log"; continue
  fi
  mkdir -p "$work/$t"
  "$bindir/$t.exe" "$work/$t" > "$log" 2>&1
  result "$t" $? "$log"
done

# banded vs unbanded (and heal-once) region equality, self-checking CTR
mkdir -p "$work/band"
python3 "$here/gen_mag.py" "$work/band/band.mag" 600
W2TMP="$work/band" OMP_TARGET_OFFLOAD=${OMP_TARGET_OFFLOAD:-DISABLED} \
  "$mp" "$here/band_vs_unbanded.ctr" 64 > "$work/band.log" 2>&1
rc=$?
if [ $rc -eq 0 ] && [ "$(grep -c 'INFO: banded op' "$work/band.log")" -lt 9 ]; then
  echo "banded path was not taken" >> "$work/band.log"; rc=98
fi
result band_vs_unbanded $rc "$work/band.log"

# RPC server: size limit, hostile header, SIZE, short read
timeout 300 python3 "$here/rpc_check.py" "$mp" > "$work/rpc.log" 2>&1
result rpc_check $? "$work/rpc.log"

echo "W2: $fails failure(s)"
exit $fails
