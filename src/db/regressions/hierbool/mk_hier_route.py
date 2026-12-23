# Three designs for the choice between the hierarchical and the flat path of a Boolean (hierbool
# regression, step 5): a cell of 140,000 boxes per layer placed twice (hardly shared: flat path) and
# 9 times (hierarchical path), and a cell of one box per layer in a 700 x 700 array (hierarchical
# path: the elements share their variants).  Layers A = 1/0, B = 2/0.
import pya
def design(name, ni, nj, nx, ny):
    ly = pya.Layout(); ly.dbu = 0.001
    A = ly.layer(1, 0); B = ly.layer(2, 0)
    c = ly.create_cell("BLOCK")
    for j in range(nj):
        for i in range(ni):
            x = 400 * i; y = 400 * j
            c.shapes(A).insert(pya.Box(x, y, x + 300, y + 100)); c.shapes(B).insert(pya.Box(x + 50, y, x + 250, y + 300))
    top = ly.create_cell("TOP")
    top.insert(pya.CellInstArray(c.cell_index(), pya.Trans(0, False, 0, 0), pya.Vector(400 * ni, 0), pya.Vector(0, 400 * nj), nx, ny))
    top.shapes(A).insert(pya.Box(-100, 1000, 120000, 1050))
    ly.write("%s/hroute_%s.oas" % (out, name))
design("x2", 400, 350, 2, 1)
design("x9", 400, 350, 9, 1)
design("array", 1, 1, 700, 700)
