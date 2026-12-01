#!/usr/bin/env python3
"""Compare MW4x4_OASIS_SELFTEST runs (run_study.sh output dirs).

  mw4x4_table.py LABEL=DIR [LABEL=DIR ...] [--latex] [--phases N]

Per run: load time (FULL TIME at the `info` mark), per-op-type wall sums (StartMarkTime /
StopMarkTime lines), top PHASE_SUMMARY phases, total wall / max RSS (time.txt), peak system
memory consumed (mem.trace), ASSERT_ZERO failures and the exit code.
"""
import re
import sys
from collections import OrderedDict
from pathlib import Path

OP_RE = re.compile(r"^\s*(\S.{0,19}?)\s+([0-9.]+) CPU seconds\.\s+([0-9.]+) REAL seconds\.\s+FULL TIME:\s+([0-9.]+)", re.M)
PH_RE = re.compile(r"^PHASE_SUMMARY (\S+)\s+(\d+)\s+([0-9.]+)\s+(\d+)", re.M)
LOAD_OPS = {"SortBuildRTree", "TreeCheckLoop", "PNumLoop", "ExtentLoop", "CompactLoad", "info", "program"}


def parse(d: Path):
    r = {"dir": str(d)}
    log = (d / "run.log").read_text(errors="replace") if (d / "run.log").exists() else ""
    ops = OrderedDict()
    load = None
    for m in OP_RE.finditer(log):
        name = m[1].strip()
        if name == "info" and load is None:
            load = float(m[4])
        if name in LOAD_OPS:
            continue
        o = ops.setdefault(name, [0, 0.0])
        o[0] += 1
        o[1] += float(m[3])
    r["ops"] = ops
    r["load"] = load
    r["phases"] = {m[1]: (int(m[2]), float(m[3])) for m in PH_RE.finditer(log)}
    r["assert_fail"] = log.count("ASSERT_ZERO fail")
    t = (d / "time.txt").read_text() if (d / "time.txt").exists() else ""
    m = re.search(r"Elapsed \(wall clock\) time .*?: (?:(\d+):)?(\d+):([0-9.]+)", t)
    r["wall"] = (int(m[1] or 0) * 3600 + int(m[2]) * 60 + float(m[3])) if m else None
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)
    r["rss"] = int(m[1]) / 1048576 if m else None
    meta = (d / "run.meta").read_text() if (d / "run.meta").exists() else ""
    m = re.search(r"RC (-?\d+)", meta)
    r["rc"] = int(m[1]) if m else None
    m = re.search(r"START_AVAIL (\d+)GB", meta)
    if m and (d / "mem.trace").exists():
        av = [int(l.split()[1]) for l in (d / "mem.trace").read_text().split("\n") if len(l.split()) > 1]
        r["sysmem"] = int(m[1]) - min(av) if av else None
    else:
        r["sysmem"] = None
    return r


def fmt(v, f="{:.1f}"):
    return "-" if v is None else f.format(v)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    latex = "--latex" in sys.argv
    nph = 15
    runs = OrderedDict()
    for a in args:
        lab, d = a.split("=", 1)
        runs[lab] = parse(Path(d))
    labs = list(runs)
    ops = OrderedDict()
    for r in runs.values():
        for k in r["ops"]:
            ops[k] = 1
    sep = " & " if latex else " | "
    end = r" \\" if latex else ""
    print(sep.join(["op (calls)"] + labs) + end)
    rows = [("load (decl hierdesign)", [fmt(runs[l]["load"]) for l in labs])]
    for k in ops:
        calls = max(runs[l]["ops"].get(k, [0, 0])[0] for l in labs)
        rows.append((f"{k} ({calls})", [fmt(runs[l]["ops"][k][1]) if k in runs[l]["ops"] else "-" for l in labs]))
    rows.append(("sum of ops", [fmt(sum(v[1] for v in runs[l]["ops"].values())) for l in labs]))
    rows.append(("total wall", [fmt(runs[l]["wall"]) for l in labs]))
    rows.append(("max RSS GB", [fmt(runs[l]["rss"]) for l in labs]))
    rows.append(("sys mem used GB", [fmt(runs[l]["sysmem"], "{:.0f}") for l in labs]))
    rows.append(("ASSERT_ZERO fails", [str(runs[l]["assert_fail"]) for l in labs]))
    rows.append(("rc", [str(runs[l]["rc"]) for l in labs]))
    for name, vals in rows:
        print(sep.join([name.replace("_", r"\_") if latex else name] + vals) + end)
    print()
    allph = OrderedDict()
    for r in runs.values():
        for k, v in sorted(r["phases"].items(), key=lambda kv: -kv[1][1]):
            allph[k] = 1
    print(sep.join(["phase"] + labs) + end)
    for k in list(allph)[:nph * 2]:
        print(sep.join([k] + [fmt(runs[l]["phases"].get(k, (0, None))[1]) for l in labs]) + end)


if __name__ == "__main__":
    main()
