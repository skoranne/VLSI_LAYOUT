# klayout -b -r dump_cases.py -rd jobs=jobs.json -rd out=cases.json -rd here=<dir with kl_loops.py>
# Clips the layouts of each documented morphology case to a window and stores the polygons (relative
# coordinates, dbu) so that make_morph_figs.py can draw them without KLayout.
import pya, json, os
exec(open(os.path.join(here, "kl_loops.py")).read())
KEEP = []   # the layouts must outlive the regions made from their shape iterators
def load(spec):
    f, l = spec["file"], spec.get("layer", 1)
    o = pya.Layout(); o.read(f); KEEP.append(o)
    if spec.get("aug"):
        return pya.Region(o.top_cells()[0].begin_shapes_rec(o.find_layer(l, 0))).merged()
    if spec.get("raw"):
        return pya.Region(o.top_cells()[0].begin_shapes_rec(o.find_layer(l, 0)))
    return loops_region(o)
def polys(R, cx, cy, box, raw=False):
    out = []
    if raw:   # every raw shape (trapezoid) clipped to the window on its own
        ps = []
        for p in R.each():
            if p.bbox().overlaps(box):
                ps += list((pya.Region(p) & pya.Region(box)).each())
    else:
        ps = list((R & pya.Region(box)).each())
    for p in ps:
        out.append({"hull": [[q.x - cx, q.y - cy] for q in p.each_point_hull()],
                    "holes": [[[q.x - cx, q.y - cy] for q in p.each_point_hole(h)] for h in range(p.holes())]})
    return out
res = {}
for name, job in json.load(open(jobs)).items():
    cx, cy, w = job["x"], job["y"], job["win"]
    box = pya.Box(cx - w, cy - w, cx + w, cy + w)
    big = pya.Box(cx - w - 20000, cy - w - 20000, cx + w + 20000, cy + w + 20000)
    layers = {}
    cache = {}
    for key, spec in job["layers"].items():
        if "file" in spec:
            R = load(spec)
            cache[key] = R
        else:   # derived: KLayout reference op applied to an earlier layer
            src = cache[spec["of"]] & pya.Region(big)
            R = src.sized(spec["size"]) if "size" in spec else src
            if "size2" in spec: R = R.sized(spec["size2"])
            cache[key] = R
        layers[key] = polys(R, cx, cy, box, raw=spec.get("raw", False))
    res[name] = {"win": w, "layers": layers}
    print("CASE", name, {k: len(v) for k, v in layers.items()})
json.dump(res, open(out, "w"))
