# File   : gen_rot.py
# Purpose: KLayout script writing the rotated inputs of the P2 (compact trapezoids / exact
#          banding) regression:  klayout -b -r gen_rot.py -rd out=DIR -rd angle=30 -rd n=24
#   rot_<angle>.oas (dbu 0.001): TOP holds one instance of ARR rotated by <angle> degrees about
#   the origin; ARR is an n x n array of CELL (pitch 2600 x 3100). CELL (fixed seed) has
#   L1/0 wires and pads, L2/0 overlapping crossing wires and contacts (so OR / AND / NOT / XOR
#   are all non-trivial), and TOP also has a few long L1 / L2 wires that span the whole array
#   (edges reaching many bands: they exercise the snap-rounding closure of the banded run);
#   long=0 leaves them out (rot_<angle>_short.oas, the memory benchmark input).
import random

import pya

out = globals().get("out", ".")
angle = float(globals().get("angle", "30"))
n = int(globals().get("n", "24"))
long_wires = int(globals().get("long", "1"))

ly = pya.Layout()
ly.dbu = 0.001
top = ly.create_cell("TOP")
arr = ly.create_cell("ARR")
cell = ly.create_cell("CELL")
l1 = ly.layer(1, 0)
l2 = ly.layer(2, 0)
rnd = random.Random(4242)
for _ in range(14):
    x, y = rnd.randrange(0, 2300), rnd.randrange(0, 2800)
    if rnd.random() < 0.5:
        cell.shapes(l1).insert(pya.Box(x, y, x + rnd.randrange(200, 900), y + rnd.randrange(30, 90)))
    else:
        cell.shapes(l1).insert(pya.Box(x, y, x + rnd.randrange(30, 90), y + rnd.randrange(200, 900)))
for _ in range(12):
    x, y = rnd.randrange(0, 2300), rnd.randrange(0, 2800)
    if rnd.random() < 0.5:
        cell.shapes(l2).insert(pya.Box(x, y, x + rnd.randrange(300, 1200), y + rnd.randrange(40, 120)))
    else:
        cell.shapes(l2).insert(pya.Box(x, y, x + rnd.randrange(40, 120), y + rnd.randrange(300, 1200)))
for _ in range(6):
    x, y = rnd.randrange(0, 2400), rnd.randrange(0, 2900)
    cell.shapes(l2).insert(pya.Box(x, y, x + 45, y + 45))
arr.insert(pya.CellInstArray(cell.cell_index(), pya.Trans(), pya.Vector(2600, 0), pya.Vector(0, 3100), n, n))
top.insert(pya.CellInstArray(arr.cell_index(), pya.ICplxTrans(1.0, angle, False, 0, 0)))
W, H = 2600 * n, 3100 * n
t = pya.ICplxTrans(1.0, angle, False, 0, 0)
for k in range(3 if long_wires else 0):
    y = (k + 1) * H // 4
    top.shapes(l1).insert(pya.Polygon(pya.Box(0, y, W, y + 70)).transformed(t))
    x = (k + 1) * W // 4
    top.shapes(l2).insert(pya.Polygon(pya.Box(x, 0, x + 90, H)).transformed(t))
ly.write("%s/rot_%d%s.oas" % (out, int(angle), "" if long_wires else "_short"))
