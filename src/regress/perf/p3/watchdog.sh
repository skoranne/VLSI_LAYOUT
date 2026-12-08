#!/bin/bash
# watchdog.sh <rss_limit_kb> cmd args... : run cmd, kill it (by PID) if its RSS exceeds the limit
# or the machine's MemAvailable drops below 30 GB. Exit status: the command's, or 137 if killed.
lim=$1; shift
"$@" &
pid=$!
while kill -0 $pid 2>/dev/null; do
  rss=$(awk '/^VmRSS:/{print $2}' /proc/$pid/status 2>/dev/null)
  avail=$(awk '/^MemAvailable:/{print $2}' /proc/meminfo)
  if [ -n "$rss" ] && [ "$rss" -gt "$lim" ]; then echo "WATCHDOG: RSS ${rss} kB > ${lim} kB, killing $pid" >&2; kill -9 $pid; fi
  if [ "$avail" -lt 31457280 ]; then echo "WATCHDOG: MemAvailable ${avail} kB < 30 GB, killing $pid" >&2; kill -9 $pid; fi
  sleep 0.2
done
wait $pid
