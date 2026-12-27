#!/bin/bash
# One design through both tools:  run_design.sh <label> <design.oas> <workdir> <limit_sec> [check] [top=CELL]
#   MP   MAGPARSER executable            (default ../../MAGPARSER.exe)
#   DVPY python of the Davinci install   (default ~/OSS_DOWNLOADS/davinci-venv/bin/python)
#   NT   threads for both tools          (default: all CPUs)
#   DVOPT extra dv_bench.py options, e.g. --mem=24; DV_MAX_RSS_GB stops an operation by size
# Runs one after another (never two at once): Davinci, MAGPARSER hierarchical, MAGPARSER flat.
# "check" adds a second pass of each with the area checks (not timed).
HERE=$(cd "$(dirname "$0")" && pwd)
LABEL=$1; D=$2; W=$3; LIM=${4:-600}; shift 4
CHECK=0; TOP=""
for a in "$@"; do case $a in check) CHECK=1;; top=*) TOP="--top=${a#top=}";; esac; done
MP=${MP:-$HERE/../../MAGPARSER.exe}
DVPY=${DVPY:-$HOME/OSS_DOWNLOADS/davinci-venv/bin/python}
NT=${NT:-$(nproc)}
mkdir -p "$W"; cd "$W" || exit 1
[ -s present.json ] || "$DVPY" "$HERE/dv_bench.py" --probe "$D" present.json $TOP > probe.log 2>&1 || { tail -3 probe.log; exit 1; }
rm -f dv.json dv.json.log
python3 "$HERE/run_dv.py" "$DVPY" "$LIM" "$D" present.json dv.json --threads=$NT $DVOPT $TOP
SKIP=$(python3 -c "import json; print(','.join(json.load(open('dv.json')).get('timed_out', [])))")
python3 "$HERE/mp_bench.py" "$MP" "$D" present.json mp_hier.json mp_hier --threads=$NT
python3 "$HERE/mp_bench.py" "$MP" "$D" present.json mp_flat.json mp_flat --threads=$NT --flat
AREA=""
if [ $CHECK = 1 ]; then
    rm -f dv_check.json dv_check.json.log
    python3 "$HERE/run_dv.py" "$DVPY" "$LIM" "$D" present.json dv_check.json --threads=$NT $DVOPT --check --skip=$SKIP $TOP
    python3 "$HERE/mp_bench.py" "$MP" "$D" present.json mp_check.json mp_check --threads=$NT --digest --oasout
    "$DVPY" "$HERE/mp_area.py" mp_check mp_area.json > mp_area.log 2>&1 && AREA="--area dv_check.json mp_area.json"
fi
python3 "$HERE/compare.py" "$LABEL" dv.json mp_hier.json mp_flat.json $AREA | tee compare.md
