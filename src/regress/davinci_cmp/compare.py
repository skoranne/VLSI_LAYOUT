#!/usr/bin/env python3
"""Table of one design's runs.

    compare.py label dv.json mp_hier.json [mp_flat.json] [--area dv_check.json mp_area.json] [--md]

Times in seconds.  The group sums take only the operations every listed run finished.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ops as O  # noqa: E402


def main():
    argv = sys.argv[1:]
    area = None
    if "--area" in argv:
        i = argv.index("--area")
        area = (json.load(open(argv[i + 1]))["ops"], json.load(open(argv[i + 2])))
        del argv[i:i + 3]
    label = argv[0]
    runs = [json.load(open(p)) for p in argv[1:] if not p.startswith("--")]
    names = ["davinci"] + ["magparser" + ("-flat" if "--flat" in r.get("flags", []) else "") for r in runs[1:]]
    kinds = {op[0]: O.GROUP[op[1]] for op in O.OPS}
    order = [op[0] for op in O.OPS if op[0] in runs[0]["ops"]]

    def t(r, k):
        e = r["ops"].get(k, {})
        return e.get("t") if "t" in e and "error" not in e and "timeout" not in e else None

    print(f"## {label}\n")
    print("| operation | " + " | ".join(names) + " | areas |")
    print("|---|" + "---:|" * len(names) + "---|")
    for k in order:
        cells = []
        for r in runs:
            e = r["ops"].get(k, {})
            if "timeout" in e:
                cells.append(f"> {e['timeout']:.0f}" if e.get("why", "time") == "time" else
                             "mem" if e["why"].startswith(("size", "memory")) else "host")
            elif "error" in e:
                cells.append("error")
            elif "skipped" in e:
                cells.append("-")
            elif "t" in e:
                cells.append(f"{e['t']:.2f}" + ("" if r is runs[0] or e.get("hier") else " f"))
            else:
                cells.append("?")
        a = ""
        if area and k in area[1]:
            da = area[0].get(k, {}).get("area_dbu2")
            a = "equal" if da == area[1][k] else ("n/a" if da is None else "DIFFER")
        print(f"| {k} | " + " | ".join(cells) + f" | {a} |")
    print()
    print("| group | ops | " + " | ".join(names) + " |")
    print("|---|---:|" + "---:|" * len(names))
    tot = [0.0] * len(runs)
    ntot = 0
    for g in ("boolean", "sizing", "selector", "distance", "predicate"):
        ks = [k for k in order if kinds[k] == g and all(t(r, k) is not None for r in runs)]
        s = [sum(t(r, k) for k in ks) for r in runs]
        for i, v in enumerate(s):
            tot[i] += v
        ntot += len(ks)
        print(f"| {g} | {len(ks)} | " + " | ".join(f"{v:.1f}" for v in s) + " |")
    print(f"| all, operations only | {ntot} | " + " | ".join(f"{v:.1f}" for v in tot) + " |")
    print("| load (open + read layers) | | " + " | ".join(f"{r.get('load') or 0:.1f}" for r in runs) + " |")
    if runs[0].get("warm"):
        print(f"| merge of the layers (Davinci, before the operations of a restarted run) | | {runs[0]['warm']:.1f} |"
              + " |" * (len(runs) - 1))
    st = [r.get("stopped") for r in runs[1:]]
    if any(st):
        print("| MAGPARSER run stopped by the memory watchdog | | | " + " | ".join(x or "" for x in st) + " |")
    print("| peak memory, GiB | | " + " | ".join(f"{r.get('peak_rss_gb') or 0:.1f}" for r in runs) + " |")
    to = [k for k in order if "timeout" in runs[0]["ops"].get(k, {})]
    if to:
        print(f"\nDavinci stopped at the time or memory limit: {', '.join(to)}.")
    er = [f"{k} ({runs[0]['ops'][k]['error'][:80]})" for k in order if "error" in runs[0]["ops"].get(k, {})]
    if er:
        print(f"\nDavinci errors: {'; '.join(er)}.")


if __name__ == "__main__":
    main()
