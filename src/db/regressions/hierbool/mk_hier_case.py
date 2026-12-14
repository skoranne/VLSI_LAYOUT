# Synthetic hierarchical OASIS for the hierbool regression: shared cells in all 8 orientations,
# separable / overlapping-pitch / mirrored arrays, parent geometry crossing arrays, two levels,
# and a second root.  Layers A = 1/0, B = 2/0.
import pya, random
random.seed(5)
ly = pya.Layout(); ly.dbu = 0.001
A = ly.layer(1, 0); B = ly.layer(2, 0)
leaf = ly.create_cell("LEAF")
leaf.shapes(A).insert(pya.Box(0, 0, 300, 100)); leaf.shapes(A).insert(pya.Box(0, 0, 100, 300))
leaf.shapes(B).insert(pya.Box(50, 50, 250, 250))
mid = ly.create_cell("MID")
for o in range(8):
    mid.insert(pya.CellInstArray(leaf.cell_index(), pya.Trans(o % 4, o >= 4, 400 * o, (o % 3) * 70)))
mid.shapes(B).insert(pya.Box(-100, 120, 3300, 160))
top = ly.create_cell("TOP")
top.insert(pya.CellInstArray(leaf.cell_index(), pya.Trans(0, False, 0, 0), pya.Vector(200, 0), pya.Vector(0, 260), 60, 40))
top.insert(pya.CellInstArray(leaf.cell_index(), pya.Trans(3, True, 20000, 0), pya.Vector(500, 0), pya.Vector(0, 500), 30, 30))
top.insert(pya.CellInstArray(mid.cell_index(), pya.Trans(1, False, 40000, 0), pya.Vector(0, 3600), pya.Vector(400, 0), 5, 3))
top.shapes(A).insert(pya.Box(-500, 5000, 60000, 5200))
top.shapes(B).insert(pya.Box(30000, -500, 30200, 20000))
for k in range(200):
    x = random.randint(0, 50000); y = random.randint(0, 12000)
    top.shapes(A if k % 2 else B).insert(pya.Box(x, y, x + random.randint(10, 900), y + random.randint(10, 900)))
top2 = ly.create_cell("TOP2")
top2.insert(pya.CellInstArray(mid.cell_index(), pya.Trans(2, False, 0, 0)))
top2.shapes(A).insert(pya.Box(-3000, -300, 0, 0))
ly.write(out)
