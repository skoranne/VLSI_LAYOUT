#!/usr/bin/env bash
# memguard.sh [min_avail_gb] -- cmd args...
# Runs cmd in its own process group; kills that group (only) if MemAvailable
# drops below min_avail_gb (default 25). GPU allocations on GB10 come from system
# memory and do not show in RSS, so we watch MemAvailable, not RSS.
MIN=${1:-25}; shift; [ "$1" = "--" ] && shift
avail_gb() { awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo; }
if [ "$(avail_gb)" -lt "$MIN" ]; then echo "memguard: MemAvailable $(avail_gb) GB < $MIN GB, refusing to start" >&2; exit 99; fi
setsid "$@" &
PID=$!
while kill -0 $PID 2>/dev/null; do
  if [ "$(avail_gb)" -lt "$MIN" ]; then
    echo "memguard: MemAvailable $(avail_gb) GB < $MIN GB, killing pgid $PID" >&2
    kill -TERM -- -$PID 2>/dev/null; sleep 2; kill -KILL -- -$PID 2>/dev/null; wait $PID; exit 98
  fi
  sleep 0.5
done
wait $PID
