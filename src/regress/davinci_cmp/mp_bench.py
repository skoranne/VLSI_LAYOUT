#!/usr/bin/env python3
"""Run the shared operation list (ops.py) in MAGPARSER and write the times as JSON.

    mp_bench.py EXE design.oas present.json out.json workdir [--flat] [--digest] [--cpu] [--threads=N]

present.json is the list of (layer, datatype) pairs the design draws (dv_bench.py --probe).
Every operation is followed by an ASSERT_ZERO of its result (level 0: it only prints), whose
timer line carries the run's wall clock; an operation's time is the difference of two of these.
--digest adds MAGPARSER_LAYER_DIGEST=1 (n, area of every result) and is not used for timing.
--oasout writes every polygon answer to workdir/results.oas (layer 100+i); mp_area.py takes the
merged area of each from it (a MAGPARSER layer is a set of boxes that may overlap, so the sum
of the box areas in the digest is not the area of the region).
"""
import json
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ops as O  # noqa: E402


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    flags = {x for x in sys.argv[1:] if x.startswith("--")}
    exe, design, present_json, out_json, work = a[:5]
    present = {tuple(p) for p in json.load(open(present_json))}
    ops = O.ops_for(present)
    os.makedirs(os.path.join(work, "tmp"), exist_ok=True)
    ctr = os.path.join(work, "bench.ctr")
    sid = {}
    with open(ctr, "w") as f:
        f.write("program davinci_cmp\n")
        f.write(f"var temp_folder {os.path.abspath(work)}/tmp/\n")
        f.write("var temporary_layers 2\nvar dag_gc %d\nvar abort_on_assert_zero 0\n" % (0 if "--oasout" in flags else 1))
        f.write("var trs_rules none\nvar trs_enable 0\n")
        if "--flat" in flags:
            f.write("var execution flat\n")
        f.write(f"decl hierdesign d = {os.path.abspath(design)}\n")
        f.write("decl memory m = nothing\n")
        # MAGPARSER keeps 10 characters of a layer name: short ids, mapped back below
        for i, op in enumerate(ops):
            sid[f"o{i:02d}"] = op[0]
            f.write(O.mp_line(op).replace(f"m:{op[0]} =", f"m:o{i:02d} =") + "\n")
            f.write(f"exec run m:z{i:02d} = m:o{i:02d} ASSERT_ZERO nothing\n")
        if "--oasout" in flags:
            # every polygon answer into one OASIS (layer 100+i), for the merged-area check
            names = " ".join(f"o{i:02d}={100 + i}:0" for i, op in enumerate(ops)
                             if O.GROUP[op[1]] != "distance")
            f.write(f"exec oasout m {os.path.abspath(work)}/results.oas {names}\n")
            json.dump({op[0]: 100 + i for i, op in enumerate(ops) if O.GROUP[op[1]] != "distance"},
                      open(os.path.join(work, "results_layers.json"), "w"))
        f.write("end\n")
    env = dict(os.environ)
    if "--digest" in flags:
        env["MAGPARSER_LAYER_DIGEST"] = "1"
    for fl in flags:
        if fl.startswith("--threads="):
            env["OMP_NUM_THREADS"] = fl.split("=", 1)[1]
    if "--cpu" in flags:
        env["OMP_TARGET_OFFLOAD"] = "DISABLED"
    log = os.path.join(work, "mp.log")
    err = os.path.join(work, "mp.err")
    # watchdog (shared host): stop the run when it grows past MP_MAX_RSS_GB or when the machine's
    # MemAvailable falls under MIN_AVAIL_GB; the operations finished so far are still reported
    max_rss = float(os.environ.get("MP_MAX_RSS_GB", "0"))
    min_avail = float(os.environ.get("MIN_AVAIL_GB", "0"))
    stopped = ""
    peak = 0.0
    t0 = time.time()
    with open(log, "w") as fo, open(err, "w") as fe:
        p = subprocess.Popen([exe, "bench.ctr", "64"], cwd=work, env=env, stdout=fo, stderr=fe)
        while p.poll() is None:
            time.sleep(1)
            rss = avail = 0.0
            try:
                for ln in open(f"/proc/{p.pid}/status"):
                    if ln.startswith("VmRSS:"):
                        rss = int(ln.split()[1]) / 1048576.0
                for ln in open("/proc/meminfo"):
                    if ln.startswith("MemAvailable:"):
                        avail = int(ln.split()[1]) / 1048576.0
            except OSError:
                continue
            peak = max(peak, rss)
            if (max_rss and rss > max_rss) or (min_avail and avail < min_avail):
                stopped = f"stopped at {rss:.1f} GiB resident, {avail:.1f} GiB available"
                p.kill()
        rc = p.wait()
    wall = time.time() - t0
    txt = open(log, errors="replace").read().splitlines()
    full = re.compile(r"^\s*(\S+)\s+[\d.]+ CPU seconds\.\s+[\d.]+ REAL seconds\. FULL TIME:\s*([\d.]+)")
    res = {"tool": "magparser", "exe": exe, "design": design, "rc": rc, "wall": wall,
           "flags": sorted(flags), "ops": {}}
    t_prev = None
    t_load = None
    k = 0            # the k-th ASSERT_ZERO timer line closes the k-th operation
    hier = False
    digests = {}
    for ln in txt:
        if "hierarchical boolean applied" in ln:
            hier = True
        m = re.match(r"LAYER_DIGEST line=\d+ layer=m:MTL_(\S+) n=(\d+) area=(\d+)", ln)
        if m and m.group(1) in sid:
            digests[sid[m.group(1)]] = (int(m.group(2)), int(m.group(3)))
        m = full.match(ln)
        if not m:
            continue
        nm, ft = m.group(1), float(m.group(2))
        if nm == "CompactLoad" and t_load is None:
            t_load = ft
            t_prev = ft
        elif nm == "ASSERT_ZERO" and k < len(ops):
            res["ops"][ops[k][0]] = {"t": ft - t_prev, "hier": hier}
            t_prev = ft
            hier = False
            k += 1
        elif nm == "END":
            res["full_time"] = ft
    for k, (n, area) in digests.items():
        if k in res["ops"]:
            res["ops"][k]["n"] = n
            res["ops"][k]["area_dbu2"] = area
    res["load"] = t_load
    res["peak_rss_gb"] = peak          # sampled once a second
    res["stopped"] = stopped
    res["missing"] = [op[0] for op in ops if op[0] not in res["ops"]]
    json.dump(res, open(out_json, "w"), indent=1)
    print(f"magparser rc={rc} wall={wall:.1f}s load={t_load} ops={len(res['ops'])}/{len(ops)} "
          f"rss={res.get('peak_rss_gb', 0):.2f}GB missing={res['missing']} {stopped}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
