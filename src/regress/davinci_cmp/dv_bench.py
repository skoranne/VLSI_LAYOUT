#!/usr/bin/env python3
"""Run the shared operation list (ops.py) in Davinci and write the times as JSON.

    dv_bench.py --probe design.oas present.json           # which layers the design draws
    dv_bench.py design.oas present.json out.json [--check] [--device=cpu|auto|gpu] [--threads=N]
                [--top=CELL] [--skip=op,op] [--done=earlier.json] [--warm]

An operation's time is the wall time of its command (Davinci runs every command when it is
called).  Layers are read before the first operation and that time is reported as "load";
the merge of a layer falls into the first command that reads it.  --check also takes the area
(polygon answers) or the count (edge-pair answers) of every result, outside the timers.

out.json is rewritten after every operation and out.json.cur names the running one, so that
run_dv.py can stop a run whose operation passes its time limit and start again without it:
--skip leaves operations out, --done takes over the results of an earlier run, --warm merges
the layers before the first operation (a restarted run would charge those merges twice).
"""
import json
import os
import resource
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ops as O  # noqa: E402


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    flags = [x for x in sys.argv[1:] if x.startswith("--")]
    t_start = time.perf_counter()
    import davinci
    top = None
    for fl in flags:
        if fl.startswith("--top="):
            top = fl.split("=", 1)[1]
    if "--probe" in flags:
        layout = davinci.Layout(a[0], top) if top else davinci.Layout(a[0])
        pairs = sorted(tuple(int(v) for v in p) for p in layout.layers)
        json.dump(pairs, open(a[1], "w"))
        print(f"top={layout.top_cell} cells={layout.cell_count} dbu={layout.dbu} flat={layout.is_flat} "
              f"layers={len(pairs)}")
        return 0
    design, present_json, out_json = a[:3]
    for fl in flags:
        if fl.startswith("--device="):
            davinci.settings.device = fl.split("=", 1)[1]
        if fl.startswith("--threads="):
            davinci.settings.threads = int(fl.split("=", 1)[1])
        if fl.startswith("--mem="):
            davinci.settings.max_memory_gb = float(fl.split("=", 1)[1])
    if not any(fl.startswith("--threads=") for fl in flags):
        davinci.settings.threads = os.cpu_count()   # the default rule gives 1 thread on a busy host
    check = "--check" in flags
    skip, done = set(), {}
    for fl in flags:
        if fl.startswith("--skip=") and fl != "--skip=":
            skip = set(fl.split("=", 1)[1].split(","))
        if fl.startswith("--done="):
            done = json.load(open(fl.split("=", 1)[1])).get("ops", {})
    present = {tuple(p) for p in json.load(open(present_json))}
    ops = O.ops_for(present)
    res = {"tool": "davinci", "design": design, "flags": flags, "ops": {}}
    t0 = time.perf_counter()
    layout = davinci.Layout(design, top) if top else davinci.Layout(design)
    res["open"] = time.perf_counter() - t0
    need = []
    for op in ops:
        for n in (op[2], op[3]):
            if n and n not in need:
                need.append(n)
    L = {}
    t0 = time.perf_counter()
    for n in need:
        t1 = time.perf_counter()
        L[n] = layout.read_layer(*O.LAYERS[n])
        res.setdefault("read", {})[n] = time.perf_counter() - t1
    res["load"] = res["open"] + time.perf_counter() - t0
    res["layers"] = {n: {"rows": int(L[n].size), "placed": int(L[n].count())} for n in need}
    try:
        res["setup"] = {k: (v if isinstance(v, (int, float, str, type(None))) else str(v))
                        for k, v in davinci.run_setup().items()}
    except Exception as e:  # noqa: BLE001
        res["setup"] = {"error": str(e)}
    if "--warm" in flags:
        t0 = time.perf_counter()
        for n in need:
            L[n].merged()
        res["warm"] = time.perf_counter() - t0

    def save():
        res["wall"] = time.perf_counter() - t_start
        res["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576.0
        json.dump(res, open(out_json + ".tmp", "w"), indent=1)
        os.replace(out_json + ".tmp", out_json)

    for op in ops:
        if op[0] in done:
            res["ops"][op[0]] = done[op[0]]
            continue
        if op[0] in skip:
            res["ops"][op[0]] = {"skipped": True}
            continue
        save()
        with open(out_json + ".cur", "w") as f:
            f.write(f"{op[0]} {time.time()}\n")
        t1 = time.perf_counter()
        try:
            r = O.dv_run(davinci, op, L)
            dt = time.perf_counter() - t1
            e = {"t": dt, "rows": int(r.size)}
            if check:
                t2 = time.perf_counter()
                if O.GROUP[op[1]] == "distance":
                    e["n"] = int(r.count())
                else:
                    e["n"] = int(r.count())
                    e["area_dbu2"] = int(r.area().value)
                e["t_check"] = time.perf_counter() - t2
            del r
        except Exception as ex:  # noqa: BLE001
            e = {"t": time.perf_counter() - t1, "error": f"{type(ex).__name__}: {ex}"[:300]}
        res["ops"][op[0]] = e
        print(f"{op[0]:28s} {e['t']:9.3f}s " + (e.get("error", "") or f"rows={e.get('rows')}"), flush=True)
    save()
    if os.path.exists(out_json + ".cur"):
        os.remove(out_json + ".cur")
    print(f"davinci wall={res['wall']:.1f}s load={res['load']:.1f}s ops={len(res['ops'])} "
          f"rss={res['peak_rss_gb']:.2f}GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
