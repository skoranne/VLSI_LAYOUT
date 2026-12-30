# KLayout (Python) reference of the CTR operator regression: EXTENTS and SNAP against Region.extents
# and Region.snapped.  klayout -b -r chk_ops.py -rd IN=in.oas   (reads ext.oas, snap35.oas, snap20x50.oas)
import pya, sys
ly = pya.Layout(); ly.read(IN)
a = pya.Region(ly.top_cell().begin_shapes_rec(ly.layer(1, 0)))
a.min_coherence = True      # polygons that touch only in a point are different polygons (PNUM): one box each
def rd(f):
    L = pya.Layout(); L.read(f); r = pya.Region()      # copied: the layout does not outlive this function
    for li in L.layer_indexes():
        it = L.top_cell().begin_shapes_rec(li)
        while not it.at_end():
            r.insert(it.shape().polygon.transformed(it.trans()))
            it.next()
    return r
bad = 0
for name, ref, f in (("EXTENTS", a.extents(), "ext.oas"), ("SNAP 0.035", a.snapped(35, 35), "snap35.oas"),
                     ("SNAP 0.02 0.05", a.snapped(20, 50), "snap20x50.oas")):
    got = rd(f); x = ref ^ got
    print("%-15s reference area %d, MAGPARSER area %d, XOR area %d" % (name, ref.area(), got.area(), x.area()))
    if not x.is_empty() or ref.is_empty(): bad += 1
print("CTR OPS KLAYOUT CHECK %s" % ("PASS" if bad == 0 else "FAIL"))
sys.exit(1 if bad else 0)
