#!/usr/bin/env bash
# MAGVIEWER_STA_CMD hook: compute critical nets for a DEF2OASIS data-lake OASIS on demand.
# Uses JuliaXLS+PhysicalImplementation (Elmore RC + NLDM STA: run_sta / net_slack_ps).
#
# Usage:
#   MAGVIEWER_STA_CMD='src/db/magviewer_sta.sh %s' MAGVIEWER design_datalake.oas
# Env:
#   BSC_JULIA   path to bsc_julia (default: ~/GITHUB/bsc_julia)
#   STA_LIB     Liberty .lib for NLDM (optional; passed to Julia hook)
#   STA_CLOCK_NS clock period ns (default 1.0)
#   STA_TOP     number of worst-slack nets to emit (default 50)
# Output: one net name per line (worst slack first) on stdout.
set -euo pipefail
OAS="${1:?usage: magviewer_sta.sh <datalake.oas>}"
BSC_JULIA="${BSC_JULIA:-$HOME/GITHUB/bsc_julia}"
DB_OASIS2DEF="${DB_OASIS2DEF:-$(dirname "$0")/db_oasis2def}"
STA_CLOCK_NS="${STA_CLOCK_NS:-1.0}"
STA_TOP="${STA_TOP:-50}"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
"$DB_OASIS2DEF" "$OAS" --def "$TMP/design.def" --lef-dir "$TMP/lef" >/dev/null
LEF=$(ls "$TMP"/lef/*.lef 2>/dev/null | head -1)
[ -n "$LEF" ] || { echo "no LEF extracted from $OAS" >&2; exit 1; }
# JuliaXLS+Physical: Elmore/D2M extraction + graph STA. Adjust to local tech/lib setup.
exec julia --project="$BSC_JULIA" -e '
using JuliaXLS, JuliaXLS.PhysicalImplementation
oas_def = ARGS[1]; lef_path = ARGS[2]; clock_ns = parse(Float64, ARGS[3]); topn = parse(Int, ARGS[4])
def = parse_def(oas_def); lef = parse_lef(lef_path)
# TechSpec/lib: set STA_LIB / STA_TECH for your PDK; load_liberty_timing(tech) provides NLDM.
lib = haskey(ENV,"STA_LIB") ? error("load .lib via your PDK loader; or use load_liberty_timing(tech)") : nothing
rules = TechRoutingRules(lef); grid = NativeRoutingGrid(rules)
lib === nothing && error("set STA_LIB/tech-specific liberty loader; run_sta needs LibertyTimingDB")
res = run_sta(def, lef, rules, grid, lib; clock_period_ns=clock_ns)
for n in first(sort(collect(keys(res.net_slack_ps)); by=k->res.net_slack_ps[k]), topn)
    println(n)
end
' "$TMP/design.def" "$LEF" "$STA_CLOCK_NS" "$STA_TOP"
