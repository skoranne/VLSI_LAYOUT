# Hierarchical photonic test layout for the REGION CTR regression (KLayout Python):
#   cell RING : ring resonator (R 10 um, w 0.5 um, 720-gon) + bus at 200 nm gap, heater (2/0)
#   cell MZI  : splitter stem, arc-bend arms (96 segments), recombiner
#   cell TAPER: 0.5 -> 3 um linear taper
#   TOP       : RING at (0,0), RING rotated 30 deg at (60,10) um, MZI at (0,-60) um,
#               TAPER rotated 17.3 deg (exact complex placement), a 45 degree waveguide
#   layers 1/0 waveguide core, 2/0 heater
#   klayout -b -r gen_pic_layout.py -rd out=pic_test.oas
import math
import pya
exec(open(__file__.replace("gen_pic_layout.py", "kl_region_check.py")).read().split("def build():")[0].split("fails = 0")[1])
ly = pya.Layout()
ly.dbu = 0.001
L1, L2 = ly.layer(1, 0), ly.layer(2, 0)
ring = ly.create_cell("RING")
ring.shapes(L1).insert(ring_poly(0, 0, 9750, 10250, 720))
ring.shapes(L1).insert(pya.Box(-20000, -10950, 20000, -10450))
ring.shapes(L2).insert(ring_poly(0, 0, 10100, 11600, 360))
mzi = ly.create_cell("MZI")
x0, y0, R, W = 0, 0, 5000, 500
mzi.shapes(L1).insert(pya.Box(x0 - 5000, y0 - 250, x0, y0 + 250))
for sgn, h in ((1, 8000), (-1, 3000)):
    mzi.shapes(L1).insert(arc_wg(x0, y0 + sgn * R, R, W, (-math.pi / 2) if sgn > 0 else (math.pi / 2), 0, 96))
    mzi.shapes(L1).insert(pya.Box(x0 + R - 250, min(y0 + sgn * R, y0 + sgn * (R + h)), x0 + R + 250, max(y0 + sgn * R, y0 + sgn * (R + h))))
    mzi.shapes(L1).insert(arc_wg(x0 + 2 * R, y0 + sgn * (R + h), R, W, math.pi, (math.pi / 2) if sgn > 0 else (3 * math.pi / 2), 96))
taper = ly.create_cell("TAPER")
taper.shapes(L1).insert(pya.Polygon([pya.Point(0, -250), pya.Point(20000, -1500), pya.Point(20000, 1500), pya.Point(0, 250)]))
top = ly.create_cell("TOP")
top.insert(pya.CellInstArray(ring.cell_index(), pya.Trans(0, 0)))
top.insert(pya.CellInstArray(ring.cell_index(), pya.ICplxTrans(1.0, 30.0, False, 60000, 10000)))
top.insert(pya.CellInstArray(mzi.cell_index(), pya.Trans(0, -60000)))
top.insert(pya.CellInstArray(taper.cell_index(), pya.ICplxTrans(1.0, 17.3, False, 40000, -30000)))
top.shapes(L1).insert(rot_rect(-30000, -30000, 30000, 500, 45))
ly.write(out)
print("wrote", out)
