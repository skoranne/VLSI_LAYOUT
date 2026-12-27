#!/usr/bin/env python3
"""Merged area of every MAGPARSER answer in results.oas (written by mp_bench.py --oasout).

    <davinci python> mp_area.py workdir out.json

Read with Davinci, whose area() counts an overlap once; an empty answer has no layer in the file.
With a dv_check.json in the current directory, only the answers Davinci itself finished are
taken: merging the others is the work Davinci was stopped in.
"""
import json
import os
import sys

import davinci


def main():
    work, out = sys.argv[1], sys.argv[2]
    names = json.load(open(os.path.join(work, "results_layers.json")))
    res = {}
    if os.path.exists("dv_check.json"):
        dv = json.load(open("dv_check.json"))["ops"]
        names = {n: l for n, l in names.items() if "area_dbu2" in dv.get(n, {})}
    path = os.path.join(work, "results.oas")
    if os.path.exists(path):
        davinci.settings.threads = os.cpu_count()
        lay = davinci.Layout(path)
        have = {tuple(int(v) for v in p) for p in lay.layers}
        for n, l in names.items():
            res[n] = int(lay.read_layer(l, 0).area().value) if (l, 0) in have else 0
    else:
        res = {n: 0 for n in names}
    json.dump(res, open(out, "w"), indent=1)
    print(f"merged areas of {len(res)} MAGPARSER answers")


if __name__ == "__main__":
    main()
