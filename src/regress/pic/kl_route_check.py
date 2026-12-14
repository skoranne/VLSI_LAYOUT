# KLayout ground truth for db_picroute output (one cell R<i> per route under TOP):
#   klayout -b -r kl_route_check.py -rd file=routes.oas -rd layer=1 -rd space=2000 -rd width=498
# Checks: every route is one connected, non-self-overlapping polygon set; routes do not overlap
# (sum of per-route merged areas == merged area of all); no space violation < space between any
# shapes (KLayout space_check on the merged layout); no width violation < width.
# Prints KLCHECK lines and "KLCHECK RESULT PASS|FAIL".
import pya
ly = pya.Layout()
ly.read(file)
li = ly.find_layer(int(layer), 0)
fails = 0
nroute = 0
sum_area = 0
nonmanh = 0
bad_conn = []
for c in ly.each_cell():
    if not c.name.startswith("R"):
        continue
    nroute += 1
    r = pya.Region(c.shapes(li))
    raw = pya.Region(c.shapes(li))
    raw.merged_semantics = False
    strange = raw.strange_polygon_check()
    m = r.merged()
    if m.count() != 1 or not strange.is_empty():
        bad_conn.append((c.name, m.count(), strange.count()))
    sum_area += m.area()
    for p in raw.each():
        for e in p.each_edge():
            if e.dx() != 0 and e.dy() != 0:
                nonmanh += 1
                break
top = ly.top_cell()
allr = pya.Region(top.begin_shapes_rec(li)).merged()
tot = allr.area()
sp = allr.space_check(int(space))
# ignore_angle 80: corners of rotated end caps are 90 degrees +- rounding (KLayout would
# flag the slightly acute ones as width violations of distance 0)
wd = allr.width_check(int(width), False, pya.Region.Euclidian, 80)
print("KLCHECK routes=%d polygons_merged=%d area_sum=%d area_merged=%d nonmanhattan_polys=%d" % (nroute, allr.count(), sum_area, tot, nonmanh))
print("KLCHECK space<%s violations=%d width<%s violations=%d" % (space, sp.count(), width, wd.count()))
if bad_conn:
    print("KLCHECK disconnected/self-overlapping routes: %s" % bad_conn[:10])
    fails += 1
if sum_area != tot:
    print("KLCHECK OVERLAP between routes: sum %d merged %d" % (sum_area, tot))
    fails += 1
if sp.count() or wd.count():
    for ep in list(sp.each())[:5]:
        print("KLCHECK space pair", ep)
    for ep in list(wd.each())[:5]:
        print("KLCHECK width pair", ep)
    fails += 1
print("KLCHECK RESULT %s" % ("PASS" if fails == 0 else "FAIL"))
