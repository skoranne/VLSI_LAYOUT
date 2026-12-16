#!/bin/bash
# KLayout sky130A_mr.drc (open_pdks, docker hpretl/iic-osic-tools) on a flat GDS/OASIS file, black box.
#   kl_drc.sh in.oas out.lyrdb TOPCELL [mem=20g]
# Options as in src/regress/drc/run_drc.py: beol=true feol=false offgrid=true floating_metal=false seal=false.
set -eu
IN="$(readlink -f "$1")"; OUT="$(readlink -f "$(dirname "$2")")/$(basename "$2")"; TOP="$3"; MEM="${4:-20g}"
D="$(dirname "$OUT")"; G="$(dirname "$IN")"
V=(-v "$D:$D"); [ "$G" != "$D" ] && V+=(-v "$G:$G")
exec docker run --rm --memory="$MEM" --user "$(id -u):$(id -g)" "${V[@]}" -w "$D" --entrypoint /foss/tools/klayout/klayout \
  hpretl/iic-osic-tools:latest -b -zz -r /foss/pdks/sky130A/libs.tech/klayout/drc/sky130A_mr.drc \
  -rd input="$IN" -rd topcell="$TOP" -rd report="$OUT" -rd feol=false -rd beol=true -rd floating_metal=false \
  -rd offgrid=true -rd seal=false -rd thr=8
