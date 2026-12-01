#!/usr/bin/env python3
"""Run a command under a shared-machine memory guard (GB10: 121 GB shared with co-tenants).

  memwatch.py [--floor-gb 10] [--resume-gb 16] [--rss-gb 60] [--max-pause 3600] -- cmd args...

* MemAvailable < floor  -> SIGSTOP the job's process group (do not let earlyoom pick a victim);
  MemAvailable > resume -> SIGCONT.  Paused longer than --max-pause -> SIGKILL.
* job RSS (process group sum) > --rss-gb -> SIGKILL (a runaway, not co-tenant pressure).
Exit code: the job's, or 137 when memwatch killed it (reason on stderr).
"""
import argparse, os, signal, subprocess, sys, time

def mem_avail_gb():
    for l in open('/proc/meminfo'):
        if l.startswith('MemAvailable:'):
            return int(l.split()[1]) / 1048576.0
    return 1e9

def group_rss_gb(pgid):
    tot = 0
    for p in os.listdir('/proc'):
        if not p.isdigit():
            continue
        try:
            if os.getpgid(int(p)) != pgid:
                continue
            for l in open(f'/proc/{p}/status'):
                if l.startswith('VmRSS:'):
                    tot += int(l.split()[1]); break
        except (OSError, ProcessLookupError):
            pass
    return tot / 1048576.0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--floor-gb', type=float, default=10.0)
    ap.add_argument('--resume-gb', type=float, default=16.0)
    ap.add_argument('--rss-gb', type=float, default=60.0)
    ap.add_argument('--max-pause', type=float, default=3600.0)
    ap.add_argument('--poll', type=float, default=1.0)
    ap.add_argument('cmd', nargs=argparse.REMAINDER)
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == '--' else a.cmd
    if not cmd:
        ap.error('no command')
    p = subprocess.Popen(cmd, start_new_session=True)
    pgid = p.pid
    paused_at, peak = None, 0.0
    while p.poll() is None:
        time.sleep(a.poll)
        rss = group_rss_gb(pgid); peak = max(peak, rss)
        if rss > a.rss_gb:
            print(f'memwatch: job RSS {rss:.1f} GB > {a.rss_gb} GB, killing', file=sys.stderr)
            os.killpg(pgid, signal.SIGKILL); p.wait(); sys.exit(137)
        av = mem_avail_gb()
        if paused_at is None and av < a.floor_gb:
            os.killpg(pgid, signal.SIGSTOP); paused_at = time.time()
            print(f'memwatch: MemAvailable {av:.1f} GB < {a.floor_gb}, paused', file=sys.stderr)
        elif paused_at is not None:
            if av > a.resume_gb:
                os.killpg(pgid, signal.SIGCONT)
                print(f'memwatch: resumed after {time.time() - paused_at:.0f} s', file=sys.stderr)
                paused_at = None
            elif time.time() - paused_at > a.max_pause:
                print('memwatch: paused too long, killing', file=sys.stderr)
                os.killpg(pgid, signal.SIGKILL); p.wait(); sys.exit(137)
    print(f'memwatch: exit {p.returncode}, peak job RSS {peak:.1f} GB', file=sys.stderr)
    sys.exit(p.returncode)

if __name__ == '__main__':
    main()
