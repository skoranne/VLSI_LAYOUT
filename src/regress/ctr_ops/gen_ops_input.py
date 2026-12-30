# KLayout (Python): input of the CTR operator regression.  klayout -b -r gen_ops_input.py -rd OUT=in.oas -rd SEED=1
# Layer 1/0: boxes on a 5 dbu grid around the origin (negative coordinates too): overlapping,
# abutting, corner to corner, L and U shapes, a ring (a hole), slivers thinner than the snap grid.
import pya, random
rnd = random.Random(int(SEED))
ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell("TOP"); l1 = ly.layer(1, 0)
def box(x, y, w, h): top.shapes(l1).insert(pya.Box(x, y, x + w, y + h))
for _ in range(260):
    x = rnd.randrange(-600, 600) * 5; y = rnd.randrange(-600, 600) * 5
    w = rnd.choice((5, 10, 15, 40, 85, 200, 400)); h = rnd.choice((5, 10, 15, 40, 85, 200, 400))
    kind = rnd.randrange(6)
    box(x, y, w, h)
    if kind == 1: box(x + w, y + h, rnd.choice((5, 30, 120)), rnd.choice((5, 30, 120)))        # corner to corner
    elif kind == 2: box(x + w, y, rnd.choice((5, 60, 300)), max(5, h // 2 // 5 * 5))           # an L
    elif kind == 3:                                                                           # a ring
        t = rnd.choice((5, 10, 25)); W = w + 2 * t + 40; H = h + 2 * t + 40
        box(x - 500, y, W, t); box(x - 500, y + H - t, W, t); box(x - 500, y, t, H); box(x - 500 + W - t, y, t, H)
    elif kind == 4: box(x + w // 2 // 5 * 5, y - 20, 15, h + 40)                               # a cross: overlap
    elif kind == 5: box(x + w + rnd.choice((5, 10, 15)), y, w, h)                              # a narrow gap
opt = pya.SaveLayoutOptions(); opt.format = "OASIS"
ly.write(OUT, opt)
