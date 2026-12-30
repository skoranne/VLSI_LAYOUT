# KLayout (Python): a random hierarchical layer stack for the hierarchical CONNECT regression.
#   klayout -b -r mk_hiernet_case.py -rd OUT=case.oas -rd BOXES=case_flat.txt -rd SEED=7 [-rd TWO=1]
# Layers 1/0 routing, 2/0 cut, 3/0 routing, 4/0 cut, 5/0 routing; boxes only, on a 10 dbu grid, so
# that corner contacts, abutting cells and cuts that only touch a wire are all frequent.
# BOXES: the flattened design as KLayout flattens it, one "layer x1 y1 x2 y2" line per box (grid
# units), the input of ref_nets.py.
import pya, random
G = 10
rnd = random.Random(int(SEED))
ly = pya.Layout(); ly.dbu = 0.001
L = [ly.layer(k, 0) for k in (1, 2, 3, 4, 5)]

def boxes(cell, n, w, h, wires):
    for _ in range(n):
        k = rnd.randrange(5)
        x = rnd.randrange(w); y = rnd.randrange(h)
        if k % 2 == 1:                       # a cut
            dx = dy = rnd.choice((1, 1, 2))
        elif rnd.random() < wires:           # a wire
            if rnd.random() < 0.5: dx, dy = rnd.randrange(3, w), 1
            else: dx, dy = 1, rnd.randrange(3, h)
        else:
            dx, dy = rnd.randrange(1, 4), rnd.randrange(1, 4)
        cell.shapes(L[k]).insert(pya.Box(x * G, y * G, (x + dx) * G, (y + dy) * G))

def place(parent, child, w, h, span):
    t = pya.Trans(rnd.randrange(4), rnd.random() < 0.4, rnd.randrange(span) * G, rnd.randrange(span) * G)
    if rnd.random() < 0.45:
        px = rnd.choice((w, w, w - 1, w + 1, w + 3)) * G; py = rnd.choice((h, h, h - 1, h + 2)) * G
        if rnd.random() < 0.2:               # a skew lattice
            parent.insert(pya.CellInstArray(child.cell_index(), t, pya.Vector(px, G), pya.Vector(-G, py), rnd.randrange(1, 5), rnd.randrange(1, 4)))
        else:
            parent.insert(pya.CellInstArray(child.cell_index(), t, pya.Vector(px, 0), pya.Vector(0, py), rnd.randrange(1, 5), rnd.randrange(1, 4)))
    else:
        parent.insert(pya.CellInstArray(child.cell_index(), t))

leaves = []
for i in range(5):
    c = ly.create_cell("LEAF%d" % i); boxes(c, rnd.randrange(4, 14), 12, 10, 0.5); leaves.append(c)
mids = []
for i in range(4):
    c = ly.create_cell("MID%d" % i); boxes(c, rnd.randrange(3, 12), 50, 40, 0.7)
    for _ in range(rnd.randrange(2, 7)): place(c, rnd.choice(leaves), 12, 10, 40)
    mids.append(c)
tops = [ly.create_cell("TOP")]
if int(globals().get("TWO", "0")): tops.append(ly.create_cell("TOP2"))
for top in tops:
    boxes(top, 40, 260, 220, 0.8)
    for _ in range(rnd.randrange(6, 12)): place(top, rnd.choice(mids), 50, 40, 200)
    for _ in range(rnd.randrange(3, 9)): place(top, rnd.choice(leaves), 12, 10, 230)
opt = pya.SaveLayoutOptions(); opt.format = "OASIS"
ly.write(OUT, opt)

# the flattened design, read back from the file
l2 = pya.Layout(); l2.read(OUT)
with open(BOXES, "w") as f:
    for top in l2.top_cells():
        for k in (1, 2, 3, 4, 5):
            li = l2.find_layer(k, 0)
            if li is None: continue
            it = pya.RecursiveShapeIterator(l2, top, li)
            while not it.at_end():
                b = it.shape().bbox().transformed(it.trans())
                f.write("%d %d %d %d %d\n" % (k, b.left // G, b.bottom // G, b.right // G, b.top // G))
                it.next()
