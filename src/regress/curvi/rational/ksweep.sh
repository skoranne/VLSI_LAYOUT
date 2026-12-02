#!/bin/bash
# ksweep.sh WORK CASE K... : rerun one case of a finished run_rational.sh WORK with the fused OVERUNDER /
# UNDEROVER refinement limited to each K (MAGPARSER_MORPH_FUSE_K), and check the fused results with the gold.
# Prints one line per K: "<case> K=<k> dA=<a> PASS|FAIL out=<o> in=<i>" for the fused OU (OP=uo: UO).
# env: MAGPARSER_EXE, KL_MOUNT, KL_IMAGE as in run_rational.sh; OP=ou (default) or uo
W=$(readlink -f "$1"); c=$2; shift 2
H=$(cd "$(dirname "$0")" && pwd)
MP=$(readlink -f "${MAGPARSER_EXE:-$H/../../../MAGPARSER.exe}")
KL_MOUNT=${KL_MOUNT:-/scratch1}
KL_IMAGE=${KL_IMAGE:-docker.io/hpretl/iic-osic-tools:2026.08}
OP=${OP:-ou}
export OMP_STACKSIZE=1G; ulimit -s unlimited
J=""
for K in "$@"; do
  D=$W/${c}_K$K; rm -rf "$D"; mkdir -p "$D/tmp"
  cp "$W/$c"/{g,s,ou,uo}.oas "$D/"
  sed -e "s#$W/$c/#$D/#g" "$W/$c/run.ctr" > "$D/run.ctr"
  ( cd "$(dirname "$MP")" && MAGPARSER_MORPH_FUSE_K=$K MAGPARSER_OAS_LOOPS=1 "$MP" "$D/run.ctr" 64 > "$D/mag.log" 2>&1 )
  J="$J klayout -b -r $H/kl_cands.py -rd case=$W/$c.json -rd res=$D -rd out=$D/c.json;"
done
podman run --rm -i --user 0:0 --security-opt label=disable -v "$KL_MOUNT:$KL_MOUNT" --entrypoint /bin/bash \
  "$KL_IMAGE" -lc "$J" > /dev/null 2>&1
for K in "$@"; do
  "$H/cgal_morph_gold" "$W/${c}_K$K/c.json" | sed -n "s/^  fused $OP .*dA=\([0-9.]*\) tube(H=[0-9.]*): \([A-Z]*\) \[out=\([0-9.]*\) in=\([0-9.]*\)\]/$c K=$K dA=\1 \2 out=\3 in=\4/p"
done
