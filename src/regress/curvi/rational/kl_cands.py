# klayout -b -r kl_cands.py -rd case=W/<case>.json -rd res=W/<case>/ -rd out=W/<case>_c.json
#   ours: MAGPARSER's exact loop export (outer loops 1/0, holes 1/1), raw rings, no merge;
#   kl  : KLayout 0.30 Region.sized (mode 2) of the merged input, composites from KLayout's own steps;
#   klst: KLayout's second step applied to *our* intermediate (ou_step, uo_step);
#   fused: MAGPARSER's fused OVERUNDER / UNDEROVER (finer-grid intermediate), raw rings.
import json, os
C = json.load(open(case)); d = C["d"][0] // C["d"][1]
def raw_rings(path):
    ly = pya.Layout(); ly.read(path); out = []
    for dt in (0, 1):
        li = ly.find_layer(1, dt)
        if li is None: continue
        for c in ly.top_cells():
            it = c.begin_shapes_rec(li)
            while not it.at_end():
                p = it.shape().polygon.transformed(it.trans())
                out.append([[q.x, q.y] for q in p.each_point_hull()])
                it.next()
    return out
def region_rings(R):
    # merged first: KLayout's sized() may return overlapping polygons, the gold reads rings even-odd
    out = []
    for p in R.merged().each():
        out.append([[q.x, q.y] for q in p.each_point_hull()])
        for h in range(p.holes()):
            out.append([[q.x, q.y] for q in p.each_point_hole(h)])
    return out
def loops_region(rings):
    R = pya.Region()
    for r in rings: R.insert(pya.Polygon([pya.Point(x, y) for x, y in r]))
    R.merged_semantics = False
    out = pya.Region(); k = 1
    while True:
        a = R.merged(False, k)
        if a.is_empty(): break
        out = out + (a - R.merged(False, k + 1)); k += 2
    return out
A = pya.Region()
for r in C["A"]: A.insert(pya.Polygon([pya.Point(x, y) for x, y in r]))
A.merge()
ours = {k: raw_rings(os.path.join(res, k + ".oas")) for k in ("g", "s", "ou", "uo")}
g, s = A.sized(d), A.sized(-d)
kl = {"g": region_rings(g), "s": region_rings(s), "ou": region_rings(g.sized(-d)), "uo": region_rings(s.sized(d))}
og, os_ = loops_region(ours["g"]), loops_region(ours["s"])
klst = {"ou": region_rings(og.sized(-d)), "uo": region_rings(os_.sized(d))}
fused = {k: raw_rings(os.path.join(res, "f" + k + ".oas")) for k in ("ou", "uo")
         if os.path.exists(os.path.join(res, "f" + k + ".oas"))}
C["cands"] = {"ours": ours, "kl": kl, "klst": klst, "fused": fused}
json.dump(C, open(out, "w"))
print("CANDS", os.path.basename(case), {k: len(v) for k, v in ours.items()})
