#!/usr/bin/env python3
"""Run dv_bench.py under a per-operation time limit.

    run_dv.py PYTHON LIMIT_SEC design.oas present.json out.json [dv_bench options]

When an operation runs past LIMIT_SEC (or the process grows past DV_MAX_RSS_GB, if set) the
Davinci process is stopped, the operation is recorded
as {"timeout": LIMIT_SEC}, and the run starts again without it (keeping the finished results,
layers merged first).  The names of the stopped operations are printed at the end; pass them
as --skip= to a timing run, which then is one clean process.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    py, limit, design, present, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
    extra = sys.argv[6:]
    timed_out = []
    why = {}
    max_rss = float(os.environ.get("DV_MAX_RSS_GB", "0"))   # stop an operation past this resident size
    min_avail = float(os.environ.get("MIN_AVAIL_GB", "0"))  # ... or when MemAvailable falls under this
    skip0 = []
    for x in extra:
        if x.startswith("--skip=") and x != "--skip=":
            skip0 = x.split("=", 1)[1].split(",")
    extra = [x for x in extra if not x.startswith("--skip=")]
    log = open(out + ".log", "a")
    rnd = 0
    while True:
        cmd = [py, os.path.join(HERE, "dv_bench.py"), design, present, out] + extra
        if skip0 or timed_out:
            cmd.append("--skip=" + ",".join(skip0 + timed_out))
        if rnd > 0:
            os.replace(out, out + ".prev")
            cmd += ["--done=" + out + ".prev", "--warm"]
        cur = out + ".cur"
        if os.path.exists(cur):
            os.remove(cur)
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        killed = None
        while p.poll() is None:
            time.sleep(2)
            try:
                name, t0 = open(cur).read().split()
            except (OSError, ValueError):
                continue
            rss = 0.0
            try:
                for ln in open(f"/proc/{p.pid}/status"):
                    if ln.startswith("VmRSS:"):
                        rss = int(ln.split()[1]) / 1048576.0
            except OSError:
                pass
            avail = 1e9
            try:
                for ln in open("/proc/meminfo"):
                    if ln.startswith("MemAvailable:"):
                        avail = int(ln.split()[1]) / 1048576.0
            except OSError:
                pass
            mem = (max_rss and rss > max_rss) or avail < min_avail
            if time.time() - float(t0) > limit or mem:
                p.kill()
                p.wait()
                killed = name
                why[name] = ("time" if not mem else
                             f"size {rss:.0f} GiB" if (max_rss and rss > max_rss) else
                             f"host {avail:.0f} GiB free at {rss:.0f} GiB")
        if killed is None:
            break
        timed_out.append(killed)
        print(f"davinci: {killed} stopped ({why[killed]}; limits {limit:.0f} s, {max_rss or 0:.0f} GiB, "
              f"{min_avail:.0f} GiB free); starting again without it", flush=True)
        rnd += 1
    res = json.load(open(out))
    for n in timed_out:
        res["ops"][n] = {"timeout": limit, "why": why[n]}
    res["timed_out"] = timed_out
    res["rc"] = p.returncode
    json.dump(res, open(out, "w"), indent=1)
    print(f"davinci rc={p.returncode} wall(last run)={res.get('wall', 0):.1f}s timed_out={','.join(timed_out) or '-'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
