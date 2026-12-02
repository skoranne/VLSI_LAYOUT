#!/bin/bash
# run_tip.sh [WORKDIR] : GROW 1 um of isosceles triangles with tip angles 10..120 deg (tips.oas).
# The tip reach must equal KLayout's mode-2 value d*(sin h + cos h), h = half tip angle:
#   (+-1 dbu) a=10 1083, 20 1159, 30 1225, 45 1307, 60 1366, 80 1409, 89 1414, 91 1402 dbu.
# Needs a KLayout on PATH (any version; reach.py only measures bounding boxes).
H=$(cd "$(dirname "$0")" && pwd)
MP=$(readlink -f "${MAGPARSER_EXE:-$H/../../../MAGPARSER.exe}")
W=${1:-$(mktemp -d)}
mkdir -p "$W"
W=$(readlink -f "$W")
cp "$H/tips.oas" "$W/"
sed "s#@W@#$W#g" "$H/run.ctr.in" > "$W/run.ctr"
( cd "$(dirname "$MP")" && OMP_STACKSIZE=1G "$MP" "$W/run.ctr" 64 > "$W/mag.log" 2>&1 )
cd "$W" && klayout -b -r "$H/reach.py"
