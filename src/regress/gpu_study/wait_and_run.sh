#!/bin/bash
# wait_and_run.sh NEED_GB BIN OUTROOT CASE MODE [K=V ...]  -- wait until MemAvailable>=NEED_GB then run_study.sh
NEED=$1; shift
while :; do av=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo); [ "$av" -ge "$NEED" ] && break; sleep 30; done
echo "launch avail=${av}GB $(date -Is)"
MIN_AVAIL_GB=${MIN_AVAIL_GB:-8} MAX_USE_GB=${MAX_USE_GB:-40} MAXL=64 "$(dirname "$0")/run_study.sh" "$@"
