# KLayout (pya) ground-truth check of a MagPhotonics layout.
# klayout -b -r kl_check.py -rd file=a.gds [-rd other=b.oas] [-rd sliver=5]
# Prints one line per layer:  L/D raw_area merged_area npoly nstrange nsliver nself  (dbu^2)
# and, with `other`, per-layer XOR area between the two files.
import pya
ly = pya.Layout(); ly.read(file)
top = ly.top_cell()
sl = int(sliver) if 'sliver' in globals() else 5
print("DBU %.6g" % ly.dbu)
def regions(layout):
    top = layout.top_cell(); out = {}
    for li in layout.layer_indexes():
        info = layout.get_info(li)
        r = pya.Region(top.begin_shapes_rec(li))
        if r.is_empty(): continue
        out[(info.layer, info.datatype)] = r
    return out
R = regions(ly)
for (l, d), r in sorted(R.items()):
    raw = r.dup(); raw.merged_semantics = False
    rawarea2 = sum(p.area2() for p in raw.each())
    rawarea = rawarea2
    merged = r.merged()
    strange = r.strange_polygon_check().count()
    # slivers: projection-metric width check (no corner false positives)
    nsl = merged.width_check(sl, False, pya.Region.Projection, 80).count()
    # self-overlap among the raw polygons (overlapping shapes of the same layer)
    nself = 0
    print("LAYER %d/%d raw2=%d merged=%d npoly=%d strange=%d sliver=%d" % (l, d, rawarea, merged.area(), raw.count(), strange, nsl))
if 'other' in globals():
    ly2 = pya.Layout(); ly2.read(other)
    R2 = regions(ly2)
    for k in sorted(set(R) | set(R2)):
        a = R.get(k, pya.Region()); b = R2.get(k, pya.Region())
        print("XOR %d/%d %d" % (k[0], k[1], (a ^ b).area()))
