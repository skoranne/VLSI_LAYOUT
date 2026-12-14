# Shot coverage check: the union of the written shots must contain the input layer exactly
# (in_not_shots == 0); extra area is limited to partially covered edge pixels.
import pya, sys
a = pya.Layout(); a.read(inp); ra = pya.Region(a.top_cell().begin_shapes_rec(a.layer(10, 0))); ra.merge()
b = pya.Layout(); b.read(shots)
rb = pya.Region()
for li in b.layer_indexes():
    rb += pya.Region(b.top_cell().begin_shapes_rec(li))
rb.merge()
miss = (ra - rb).area(); extra = (rb - ra).area()
edge_pixels = ra.edges().length() / float(px)        # upper bound on partially covered pixels
ok = miss == 0 and extra <= edge_pixels * float(px) * float(px)
print("MBWCHECK in_area=%d shot_area=%d in_not_shots=%d shots_not_in=%d edge_bound=%d %s" % (
    ra.area(), rb.area(), miss, extra, int(edge_pixels * float(px) ** 2), "OK" if ok else "MISMATCH"))
