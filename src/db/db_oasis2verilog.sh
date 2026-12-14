#!/usr/bin/env bash
# OASIS (DEF2OASIS data lake) -> gate-level Verilog.
# Usage: db_oasis2verilog.sh in.oas out.v [--lef LEF ...]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
BIN="$ROOT/src/db"
IN="$1"; OUT="$2"; shift 2
TMP="${TMPDIR:-/tmp}/o2v_$$"; mkdir -p "$TMP/lef"
LEF_ARGS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --lef) LEF_ARGS+=("$2"); shift 2;;
    *) shift;;
  esac
done
"$BIN/db_oasis2def" "$IN" "$TMP/rt.def" --lef-dir "$TMP/lef" >/dev/null
LEF_MAIN=""
for f in "$TMP/lef"/*.lef; do [ -f "$f" ] && LEF_MAIN="$f" && break; done
if [ -n "$LEF_MAIN" ]; then
  "$BIN/db_def2verilog" "$TMP/rt.def" "$LEF_MAIN" "$OUT"
else
  "$BIN/db_def2verilog" "$TMP/rt.def" "$OUT"
fi
