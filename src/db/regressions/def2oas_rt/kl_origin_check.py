# KLayout (Python): every placement of a macro with a non-zero LEF ORIGIN must put the macro's
# box (layer 68/20 of negorg.gds, which spans -ORIGIN .. -ORIGIN+SIZE) with its lower-left
# corner on the DEF placement point, in all 8 orientations (LEF/DEF manual: ORIGIN aligns the
# macro with the COMPONENT placement point).
#   klayout -b -r kl_origin_check.py -rd layout=X.oas -rd def=negtop.def
import pya

g = globals()
want = {}
for line in open(g["def"]):
    t = line.split()
    if len(t) > 8 and t[0] == "-" and t[2] == "negorg":
        want[t[1]] = (int(t[6]), int(t[7]), t[9])
ly = pya.Layout()
ly.read(g["layout"])
top = ly.cell("negtop")
L = ly.layer(68, 20)
got = []
for inst in top.each_inst():
    if inst.cell.name == "negorg":
        b = inst.cell.bbox_per_layer(L).transformed(inst.trans)
        got.append((b.left, b.bottom, str(inst.trans)))
pts = sorted((x, y) for x, y, _ in want.values())
ok = sorted((x, y) for x, y, _ in got) == pts and len(got) == 8
for x, y, t in sorted(got):
    print("placement %-14s box lower-left (%d, %d)" % (t, x, y))
print("ORIGIN CHECK: %s (%d placements, %d expected)" % ("PASS" if ok else "FAIL", len(got), len(want)))
