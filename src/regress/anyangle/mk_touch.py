# KLayout (Python): any-angle shapes that meet only in points, for the PNUM rule "a common point
# does not join polygons" (run_touch.sh).   klayout -b -r mk_touch.py -rd out=touch.oas
# Layer 1/0: a chain of diamonds (vertex on vertex), two wedges that open upwards from one point (the
# same key vertex), an apex on the middle of an edge, four squares around an empty one, a band
# that closes on itself in one point (no hole), a ring (one hole), triangles of odd slopes, vertex on
# vertex; all repeated at a second place.  Layer 2/0: one far box (TRAPBOOL wants two layers).
import pya
ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell("TOP"); l1 = ly.layer(1, 0); l2 = ly.layer(2, 0)
def P(pts, dx=0, dy=0):
    top.shapes(l1).insert(pya.Polygon([pya.Point(x + dx, y + dy) for x, y in pts]))
def diamond(cx, cy, r, dx, dy):
    P([(cx - r, cy), (cx, cy - r), (cx + r, cy), (cx, cy + r)], dx, dy)
for (dx, dy) in ((0, 0), (40000, 23000)):
    for k in range(6):                                   # chain: 6 polygons
        diamond(1000 + 600 * k, 1000, 300, dx, dy)
    P([(8000, 0), (7700, 500), (7900, 500)], dx, dy)     # two wedges from (8000, 0): 2 polygons, one key
    P([(8000, 0), (8100, 500), (8300, 500)], dx, dy)
    P([(10000, 1000), (11000, 1500), (10800, 1900), (9800, 1400)], dx, dy)   # slanted bar
    P([(10500, 1250), (10900, 700), (10300, 600)], dx, dy)                     # apex on the bar's lower edge
    for (i, j) in ((0, 1), (1, 0), (2, 1), (1, 2)):      # 4 squares around an empty one, corner on corner: 4 polygons, no hole
        P([(12000 + 400 * i, 400 * j), (12400 + 400 * i, 400 * j), (12400 + 400 * i, 400 + 400 * j), (12000 + 400 * i, 400 + 400 * j)], dx, dy)
    # a band that closes on itself in the point (16000, 0): one polygon, no hole
    P([(16000, 0), (17000, 1000), (16000, 2000), (15000, 1000), (16000, 0),
       (15300, 1000), (16000, 1700), (16700, 1000)], dx, dy)
    # a ring: one polygon, one hole
    P([(19000, 0), (20000, 1000), (19000, 2000), (18000, 1000)], dx, dy)
    # odd slopes, vertex on vertex
    P([(21000, 0), (21700, 300), (21200, 900)], dx, dy)
    P([(21700, 300), (22400, 100), (22300, 800)], dx, dy)
h = pya.Region(pya.Polygon([pya.Point(19000, 400), pya.Point(19600, 1000), pya.Point(19000, 1600), pya.Point(18400, 1000)]))
r = pya.Region(top.begin_shapes_rec(l1))
r2 = r - h - h.moved(40000, 23000)
top.shapes(l1).clear(); top.shapes(l1).insert(r2)
top.shapes(l2).insert(pya.Box(-9000, -9000, -8000, -8000))
ly.write(out)
