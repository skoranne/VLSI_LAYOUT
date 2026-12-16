# LVS-level check of a metal fill with KLayout's net extraction (LayoutToNetlist), independent of
# db_metalfill:
#   klayout -b -r kl_lvs_check.py -rd orig=design.oas -rd fill=fill.oas
# The conductor stack li1 / mcon / met1 / via / met2 / via2 / met3 / via3 / met4 / via4 / met5
# (drawing + pin datatypes) is extracted twice: the design alone (N0 nets) and the design with
# every fill shape (L/28 of fill.oas) connected as part of its metal layer.  The fill leaves the
# design's connectivity unchanged iff every fill polygon is a net of its own and no design net
# merged with fill or with another design net:
#        N_with_fill == N0 + (number of merged fill polygons)
# (a fill touching a net would join it, a fill bridging two nets would merge them; either lowers
# the count).
import pya

STACK = [("li1", 67, 20, 56), ("mcon", 67, 44, None), ("met1", 68, 20, 36), ("via", 68, 44, None),
         ("met2", 69, 20, 41), ("via2", 69, 44, None), ("met3", 70, 20, 34), ("via3", 70, 44, None),
         ("met4", 71, 20, 51), ("via4", 71, 44, None), ("met5", 72, 20, 59)]

ly = pya.Layout(); ly.read(orig)
lf = pya.Layout(); lf.read(fill)
top = ly.top_cell()
# copy the fill into the design layout (flat, on L/28 layers of ly)
nfill = 0
for name, g, d, fl in STACK:
    if fl is None:
        continue
    src = pya.Region(lf.top_cell().begin_shapes_rec(lf.layer(fl, 28)))
    src.merge()
    nfill += src.count()
    top.shapes(ly.layer(fl, 28)).insert(src)

def nets(with_fill):
    l2n = pya.LayoutToNetlist(pya.RecursiveShapeIterator(ly, top, []))
    regs = {}
    for name, g, d, fl in STACK:
        r = l2n.make_layer(ly.layer(g, d), name)
        if d == 20:
            r2 = l2n.make_layer(ly.layer(g, 16), name + "_pin")
            r = r + r2
        if with_fill and fl is not None:
            r = r + l2n.make_layer(ly.layer(fl, 28), name + "_fill")
        if d == 20:
            l2n.register(r, name + "_all")
        regs[name] = r
    for name, *_ in STACK:
        l2n.connect(regs[name])
    for i in range(1, len(STACK) - 1, 2):
        l2n.connect(regs[STACK[i][0]], regs[STACK[i - 1][0]])
        l2n.connect(regs[STACK[i][0]], regs[STACK[i + 1][0]])
    l2n.extract_netlist()
    c = l2n.netlist().circuit_by_name(top.name)
    return sum(1 for _ in c.each_net()) if c else 0

n0 = nets(False)
n1 = nets(True)
ok = n1 == n0 + nfill
print("KLLVS design nets=%d fill polygons=%d nets with fill=%d expected=%d -> %s" % (n0, nfill, n1, n0 + nfill, "PASS" if ok else "FAIL"))
