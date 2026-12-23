#!/usr/bin/env python3
"""Group sums of one design, pairwise: Davinci against each MAGPARSER run on the operations
both finished (compare.py sums over the operations all runs finished, which says little when
one run was stopped early).

    summary.py label dv.json mp_a.json [mp_b.json ...]
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ops as O  # noqa: E402

GROUPS = ("boolean", "sizing", "selector", "distance", "predicate")


def t(r, k):
    e = r["ops"].get(k, {})
    return e.get("t") if "t" in e and "error" not in e and "timeout" not in e else None


def main():
    label = sys.argv[1]
    dv = json.load(open(sys.argv[2]))
    kinds = {op[0]: O.GROUP[op[1]] for op in O.OPS}
    order = [op[0] for op in O.OPS if op[0] in dv["ops"]]
    stopped = [k for k in order if "timeout" in dv["ops"][k]]
    print(f"### {label}\n")
    print("| MAGPARSER run | group | ops | Davinci, s | MAGPARSER, s | Davinci / MAGPARSER |")
    print("|---|---|---:|---:|---:|---:|")
    for p in sys.argv[3:]:
        mp = json.load(open(p))
        name = "flat" if "--flat" in mp.get("flags", []) else "hierarchical"
        td = tm = 0.0
        n = 0
        for g in GROUPS:
            ks = [k for k in order if kinds[k] == g and t(dv, k) is not None and t(mp, k) is not None]
            if not ks:
                continue
            a = sum(t(dv, k) for k in ks)
            b = sum(t(mp, k) for k in ks)
            td += a
            tm += b
            n += len(ks)
            print(f"| {name} | {g} | {len(ks)} | {a:.1f} | {b:.1f} | {a / b:.2f} |")
        print(f"| {name} | all | {n} | {td:.1f} | {tm:.1f} | {td / tm:.2f} |")
        mem = f"{mp.get('peak_rss_gb') or 0:.1f} GiB"
        extra = f"; stopped: {mp['stopped']}" if mp.get("stopped") else ""
        nd = len([k for k in order if t(mp, k) is not None])
        print(f"| {name} | finished {nd} of {len(order)}, peak {mem}{extra} | | | | |")
    print(f"\nDavinci: load {dv.get('load') or 0:.1f} s, layer merge of a restarted run {dv.get('warm') or 0:.1f} s, "
          f"peak {dv.get('peak_rss_gb') or 0:.1f} GiB; stopped at a limit in {len(stopped)} of {len(order)}"
          + (f" ({', '.join(stopped)})" if stopped else "") + ".\n")


if __name__ == "__main__":
    main()
