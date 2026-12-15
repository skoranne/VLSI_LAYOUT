# KLayout (pya) generator: nested, deep, arrayed hierarchical design for the hierarchical
# POLYGON / EDGE topological selectors.  Layers: A = 1/0, B = 2/0.  dbu 0.001.
#   klayout -b -r mk_hiertopo_case.py -rd out=case.oas [-rd seed=N]
# Structure (depth 7 from TOP to the leaves):
#   LEAF_*      shapes on A and B: overlaps, edge touches, corner-only touches, A inside B,
#               B inside A, equal shapes, B polygons bridging two A polygons, ...
#   ROW_*       1-D arrays of leaves.  Pitch = width + gap; gap 0 makes the cells abut, so
#               polygons merge across them (an I2 interaction).  Instances are rotated or
#               mirrored (D4).
#   TILE_*      2-D arrays of rows plus parent-local A/B geometry that crosses some
#               instances (an I1 interaction).
#   BLOCK, CORE, CHIP: deep nesting with all 8 orientations, abutting / overlapping / gapped
#               arrays, a shared sub-cell placed at several levels, a magnified (x2) instance.
#   TOP         the CHIP array, isolated blocks (clean I0 references), and top-level shapes.
import pya, random

seed = int(globals().get("seed", "7"))
rnd = random.Random(seed)
ly = pya.Layout()
ly.dbu = 0.001
LA = ly.layer(1, 0)
LB = ly.layer(2, 0)

def box(c, l, x1, y1, x2, y2):
    c.shapes(l).insert(pya.Box(x1, y1, x2, y2))

def poly(c, l, pts):
    c.shapes(l).insert(pya.Polygon([pya.Point(x, y) for x, y in pts]))

leaves = []
# LEAF_0: an A polygon overlapped by B; A and B touching on an edge; a corner-only touch
c = ly.create_cell("LEAF_0")
box(c, LA, 0, 0, 40, 20); box(c, LB, 30, 10, 50, 30)         # overlap
box(c, LA, 0, 30, 20, 50); box(c, LB, 20, 30, 30, 50)        # edge touch, no overlap
box(c, LA, 60, 0, 70, 10); box(c, LB, 70, 10, 80, 20)        # corner-only touch
leaves.append(c)
# LEAF_1: A inside B, B inside A, equal shapes, an L-shaped A cut into two boxes
c = ly.create_cell("LEAF_1")
box(c, LB, 0, 0, 40, 40); box(c, LA, 10, 10, 30, 30)         # A inside B
box(c, LA, 50, 0, 90, 40); box(c, LB, 60, 10, 80, 30)        # B inside A (CONTAINS)
box(c, LA, 0, 50, 20, 70); box(c, LB, 0, 50, 20, 70)         # EQUAL
box(c, LA, 40, 50, 60, 60); box(c, LA, 40, 60, 50, 80)       # L (one polygon, two boxes)
leaves.append(c)
# LEAF_2: a B bridge over two A polygons (OVERLAPS); A touching the cell edge (abutment merges)
c = ly.create_cell("LEAF_2")
box(c, LA, 0, 0, 20, 10); box(c, LA, 30, 0, 50, 10); box(c, LB, 10, 2, 40, 8)
box(c, LA, 0, 20, 60, 25)                                    # rail along the full width
poly(c, LB, [(5, 30), (25, 30), (25, 40), (15, 40), (15, 50), (5, 50)])   # L-shaped B
box(c, LA, 10, 35, 20, 45)
leaves.append(c)
# LEAF_3: random rectilinear clutter
c = ly.create_cell("LEAF_3")
for _ in range(10):
    x, y = rnd.randrange(0, 50), rnd.randrange(0, 50)
    box(c, LA if rnd.random() < 0.6 else LB, x, y, x + rnd.randrange(2, 15), y + rnd.randrange(2, 15))
leaves.append(c)

def bbox(c):
    b = c.bbox()
    return b.left, b.bottom, b.right, b.top

def trans(rot, mirror, x, y):
    return pya.Trans(rot, mirror, x, y)

rows = []
for i, lf in enumerate(leaves):
    r = ly.create_cell("ROW_%d" % i)
    x1, y1, x2, y2 = bbox(lf)
    w = x2 - x1
    gap = [0, 0, 3, 7][i]
    r.insert(pya.CellInstArray(lf.cell_index(), trans(0, False, -x1, 0), pya.Vector(w + gap, 0), pya.Vector(0, 0), 5, 1))
    # a mirrored / rotated copy beside it
    r.insert(pya.CellInstArray(lf.cell_index(), trans(rnd.randrange(4), rnd.random() < 0.5, 6 * (w + gap) + 200, 0)))
    rows.append(r)

tiles = []
for i, rw in enumerate(rows):
    t = ly.create_cell("TILE_%d" % i)
    x1, y1, x2, y2 = bbox(rw)
    h = y2 - y1
    gap = [0, 2, 0, 5][i]
    t.insert(pya.CellInstArray(rw.cell_index(), trans(0, False, 0, -y1), pya.Vector(0, 0), pya.Vector(0, h + gap), 1, 4))
    # parent-local geometry crossing some instances (I1)
    box(t, LA, 15, -5, 22, 2 * h)
    box(t, LB, 100, h // 2, 400, h // 2 + 6)
    tiles.append(t)

block = ly.create_cell("BLOCK")
for i, tl in enumerate(tiles):
    x1, y1, x2, y2 = bbox(tl)
    block.insert(pya.CellInstArray(tl.cell_index(), trans(i % 4, i % 2 == 1, 1200 * i, 0)))
shared = leaves[1]
block.insert(pya.CellInstArray(shared.cell_index(), trans(1, True, -300, -300)))       # shared deep cell

core = ly.create_cell("CORE")
bx1, by1, bx2, by2 = bbox(block)
bw, bh = bx2 - bx1, by2 - by1
core.insert(pya.CellInstArray(block.cell_index(), trans(0, False, -bx1, -by1), pya.Vector(bw, 0), pya.Vector(0, bh + 40), 2, 2))   # abutting in x
core.insert(pya.CellInstArray(block.cell_index(), trans(2, False, 3 * bw + 500, 2 * bh)))                                       # rotated 180
core.insert(pya.CellInstArray(shared.cell_index(), pya.CplxTrans(2.0, 0, False, -800, -800)))                                   # magnified x2
box(core, LB, bw - 50, -20, bw + 50, 2 * bh)                                                                                      # B across the abutment

chip = ly.create_cell("CHIP")
cx1, cy1, cx2, cy2 = bbox(core)
chip.insert(pya.CellInstArray(core.cell_index(), trans(0, False, -cx1, -cy1), pya.Vector(cx2 - cx1 + 1000, 0), pya.Vector(0, cy2 - cy1 + 1000), 2, 2))
chip.insert(pya.CellInstArray(core.cell_index(), trans(3, True, -5000, 0)))

top = ly.create_cell("TOP")
hx1, hy1, hx2, hy2 = bbox(chip)
top.insert(pya.CellInstArray(chip.cell_index(), trans(0, False, 0, 0)))
for k in range(8):                                    # isolated blocks: clean I0 references
    top.insert(pya.CellInstArray(block.cell_index(), trans(k % 4, k >= 4, hx2 + 3000 + 2500 * k, 0)))
box(top, LA, hx1 - 500, hy1 - 500, hx1 - 400, hy2)    # top-level shapes
box(top, LB, hx1 - 450, hy1 - 600, hx1 - 300, hy1 - 450)
ly.write(out)
