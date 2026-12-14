# Large regular array (300 x 300) for the hierbool regression: the flattened AND result has
# 90,300 boxes, above MAGPARSER's 65,536-box compaction threshold (exercises the hook's
# flattened read of a hierarchical result).  Layers A = 1/0, B = 2/0.
import pya
ly = pya.Layout(); ly.dbu = 0.001
A = ly.layer(1, 0); B = ly.layer(2, 0)
leaf = ly.create_cell("LEAF")
leaf.shapes(A).insert(pya.Box(0, 0, 300, 100)); leaf.shapes(B).insert(pya.Box(50, 0, 250, 300))
top = ly.create_cell("TOP")
top.insert(pya.CellInstArray(leaf.cell_index(), pya.Trans(0, False, 0, 0), pya.Vector(400, 0), pya.Vector(0, 400), 300, 300))
top.shapes(A).insert(pya.Box(-100, 1000, 120000, 1050))
ly.write(out)
