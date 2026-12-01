#!/bin/bash
# Sequential MW4x4_OASIS_SELFTEST comparison runs (one heavy job at a time, memory-gated).
#   chain_mw4x4sel.sh BIN CASE [CASE ...]   CASE in: omp native serialcc noheal dump
cd "$(dirname "$0")"
BIN=$1; shift
COMMON="MAGPARSER_BAND_BOXES=${BAND_BOXES:-16000000} MAGPARSER_GPU_MEM_BUDGET=${GPU_BUDGET:-2}"
for c in "$@"; do
  [ "$c" = dump ] || ln -sf ${CTRSRC:-study_mw4x4sel.ctr} study_mw4x4sel${TAG}_$c.ctr
  case $c in
    base)     X="" ;;
    omp)      X="MAGPARSER_KERNEL_IMPL=omp" ;;
    native)   X="MAGPARSER_KERNEL_IMPL=native" ;;
    serialcc) X="MAGPARSER_KERNEL_IMPL=serial" ;;
    noheal)   X="MAGPARSER_BAND_HEAL_ONCE=0" ;;
    dump)     ln -sf study_mw4x4sel_dumpctr.ctr study_mw4x4sel_dump.ctr; mkdir -p /tmp/claude-1000/-home-skoranne-GITHUB-VLSI-LAYOUT-src/c7b6ea0c-4ad2-4f0e-b73d-58ee00604c22/scratchpad/kdump; X="MAGPARSER_DUMP_KERNEL_INPUTS=/tmp/claude-1000/-home-skoranne-GITHUB-VLSI-LAYOUT-src/c7b6ea0c-4ad2-4f0e-b73d-58ee00604c22/scratchpad/kdump MAGPARSER_DUMP_MAX=3" ;;
  esac
  echo "== $c $(date -Is)"
  for try in 1 2 3 4; do
    MIN_AVAIL_GB=${MIN_AVAIL_GB:-8} MAX_USE_GB=200 ./wait_and_run.sh ${NEED_GB:-36} "$BIN" out_mw4x4sel mw4x4sel${TAG}_$c gpu $COMMON $X
    grep -q WATCHDOG out_mw4x4sel/mw4x4sel${TAG}_$c/gpu/run.meta || break
    mv out_mw4x4sel/mw4x4sel${TAG}_$c/gpu out_mw4x4sel/mw4x4sel${TAG}_$c/gpu_killed_$try.$$
    echo "retry $c after watchdog kill ($try)"; sleep 120
  done
  tail -2 out_mw4x4sel/mw4x4sel${TAG}_$c/gpu/run.meta
done
