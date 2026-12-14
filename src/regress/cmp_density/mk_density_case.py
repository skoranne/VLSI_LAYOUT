# Synthetic SKY130-like met1/met2 layout for the CMP density regression: dense macro blocks, a
# sparse routing region, a prBoundary (235/4) die outline that is larger than the metal bbox.
import pya, random
random.seed(7)
ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell("CMPTOP")
m1 = ly.layer(68, 20); m2 = ly.layer(69, 20); pr = ly.layer(235, 4)
top.shapes(pr).insert(pya.Box(0, 0, 1500000, 1200000))
blk = ly.create_cell("DENSE")              # 100 x 100 um block, ~80% met1
for k in range(20):
    blk.shapes(m1).insert(pya.Box(0, k * 5000, 100000, k * 5000 + 4000))
top.insert(pya.CellInstArray(blk.cell_index(), pya.Trans(50000, 50000), pya.Vector(120000, 0), pya.Vector(0, 120000), 4, 4))
for k in range(400):                       # sparse wires
    x = random.randint(600000, 1400000); y = random.randint(20000, 1150000)
    top.shapes(m1).insert(pya.Box(x, y, x + random.randint(140, 30000), y + 140))
    top.shapes(m2).insert(pya.Box(y, x - 300000, y + 140, x - 300000 + random.randint(140, 30000)))
ly.write(out)
