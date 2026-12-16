# KLayout (pya) generator: a nested, deep, arrayed metal / via design for the hierarchical
# DIMENSIONAL checks.  A = metal 1/0, B = via 2/0.  Every via lies inside the metal of its own
# cell (B inside A), as in a real via / metal stack.
#   klayout -b -r mk_hierdim_case.py -rd out=case.oas [-rd seed=N]
# Structure:
#   VIA_*    a metal pad with 1-3 vias at margins 0..6 (0 = the via edge on the metal edge)
#   WIRE_*   a metal wire with vias, plus narrow necks (WIDTH) and notches (SPACE)
#   ROW_*    1-D arrays at pitch = width (abutting: the metal merges across cells) or
#            width + gap, with gap in 1..14 (SPACE near or past the threshold)
#   BANK     2-D arrays of rows in all 8 orientations, plus parent-local straps with vias that
#            cross instances (I1)
#   TOP      BANK arrays (abutting / gapped), isolated rotated banks (I0), top-level metal and vias
import pya, random

seed = int(globals().get("seed", "5"))
rnd = random.Random(seed)
ly = pya.Layout(); ly.dbu = 0.001
LA, LB = ly.layer(1, 0), ly.layer(2, 0)
def box(c, l, x1, y1, x2, y2): c.shapes(l).insert(pya.Box(x1, y1, x2, y2))
def bbox(c): b = c.bbox(); return b.left, b.bottom, b.right, b.top

leaves = []
for i in range(4):
    c = ly.create_cell("VIA_%d" % i)
    w, h = rnd.randrange(10, 24), rnd.randrange(10, 24)
    box(c, LA, 0, 0, w, h)
    for _ in range(rnd.randrange(1, 4)):
        vw, vh = rnd.randrange(2, 5), rnd.randrange(2, 5)
        m = rnd.randrange(0, 7)
        x = rnd.randrange(m, max(m + 1, w - vw - m + 1)); y = rnd.randrange(m, max(m + 1, h - vh - m + 1))
        box(c, LB, x, y, min(x + vw, w), min(y + vh, h))
    leaves.append(c)
for i in range(3):
    c = ly.create_cell("WIRE_%d" % i)
    L = rnd.randrange(30, 60); t = rnd.randrange(4, 9)
    box(c, LA, 0, 0, L, t)
    nx = rnd.randrange(5, L - 10)
    box(c, LA, nx, t, nx + rnd.randrange(2, 6), t + rnd.randrange(3, 8))          # neck (WIDTH)
    box(c, LA, nx + 9, t, nx + 12, t + 5)                                          # notch with the neck (SPACE)
    for k in range(rnd.randrange(1, 4)):
        x = rnd.randrange(0, L - 3); box(c, LB, x, rnd.randrange(0, max(1, t - 3)), x + 2, min(t, 3 + rnd.randrange(0, t)))
    leaves.append(c)

rows = []
for i, lf in enumerate(leaves):
    r = ly.create_cell("ROW_%d" % i)
    x1, y1, x2, y2 = bbox(lf); w = x2 - x1
    gap = [0, 1, 3, 7, 0, 11, 14][i % 7]
    r.insert(pya.CellInstArray(lf.cell_index(), pya.Trans(0, False, -x1, -y1), pya.Vector(w + gap, 0), pya.Vector(0, 0), 4, 1))
    rows.append(r)
bank = ly.create_cell("BANK")
y = 0
for i, rw in enumerate(rows):
    x1, y1, x2, y2 = bbox(rw)
    rot, mir = i % 4, (i // 4) % 2 == 1
    t = pya.Trans(rot, mir, 0, 0)
    bb = rw.bbox().transformed(t)
    bank.insert(pya.CellInstArray(rw.cell_index(), pya.Trans(rot, mir, -bb.left + 400 * i, -bb.bottom)))
# parent-local straps with vias crossing the instances (I1)
box(bank, LA, -5, 30, 2800, 36); box(bank, LB, 100, 31, 103, 35); box(bank, LB, 1300, 30, 1303, 33)

top = ly.create_cell("TOP")
bx1, by1, bx2, by2 = bbox(bank); bw, bh = bx2 - bx1, by2 - by1
top.insert(pya.CellInstArray(bank.cell_index(), pya.Trans(0, False, -bx1, -by1), pya.Vector(bw, 0), pya.Vector(0, bh + 6), 2, 2))   # abutting in x, gap 6 in y
for k in range(6):                                                                                                               # isolated: I0
    top.insert(pya.CellInstArray(bank.cell_index(), pya.Trans(k % 4, k >= 4, 3 * bw + 600 + 1500 * k, 0)))
box(top, LA, -40, -40, -20, 2 * bh); box(top, LB, -35, 0, -32, 4)
ly.write(out)
