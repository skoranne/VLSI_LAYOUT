# KLayout (Python): a memory-like array for the hierarchical CONNECT regression and benchmark.
#   klayout -b -r mk_array_case.py -rd OUT=arr.oas -rd NX=256 -rd NY=256
# A bit cell (layers 1/0 routing, 2/0 cut, 3/0 routing, 4/0 cut, 5/0 routing) placed NX x NY at its
# own pitch: the word line (1/0) abuts along x, the bit line (3/0) along y, a cut joins a local
# node to each; every 8th column a strap cell in a second array ties the word lines to 5/0 rails.
# Nets of the flat design: NY word lines (through the straps: one rail per row on 5/0), NX bit
# lines, and the isolated local nodes: closed form printed as "expect nets=...".
import pya
NX = int(NX); NY = int(NY)
PX, PY = 400, 300
ly = pya.Layout(); ly.dbu = 0.001
L = [ly.layer(k, 0) for k in (1, 2, 3, 4, 5)]
bit = ly.create_cell("BIT")
bit.shapes(L[0]).insert(pya.Box(0, 100, PX, 150))          # word line, edge to edge in x
bit.shapes(L[2]).insert(pya.Box(150, 0, 200, PY))          # bit line, edge to edge in y
bit.shapes(L[0]).insert(pya.Box(20, 200, 120, 260))        # a local node on 1/0 ...
bit.shapes(L[1]).insert(pya.Box(40, 210, 80, 250))         # ... with a cut ...
bit.shapes(L[2]).insert(pya.Box(30, 205, 90, 255))         # ... to a 3/0 island (not the bit line)
bit.shapes(L[1]).insert(pya.Box(160, 110, 190, 140))       # word line to bit line?  no: see below
bit.shapes(L[2]).insert(pya.Box(300, 20, 360, 80))         # a floating 3/0 island
# the cut at (160,110) would short word and bit lines: keep it off the word line instead
bit.shapes(L[1]).clear()
bit.shapes(L[1]).insert(pya.Box(40, 210, 80, 250))
strap = ly.create_cell("STRAP")
strap.shapes(L[1]).insert(pya.Box(10, 105, 40, 145))       # 1/0 word line up to 3/0 pad
strap.shapes(L[2]).insert(pya.Box(0, 95, 50, 155))
strap.shapes(L[3]).insert(pya.Box(10, 105, 40, 145))       # 3/0 pad up to the 5/0 rail
strap.shapes(L[4]).insert(pya.Box(0, 90, 8 * PX, 160))     # the 5/0 rail of the row, abuts the next strap
top = ly.create_cell("TOP")
top.insert(pya.CellInstArray(bit.cell_index(), pya.Trans(0, 0), pya.Vector(PX, 0), pya.Vector(0, PY), NX, NY))
top.insert(pya.CellInstArray(strap.cell_index(), pya.Trans(250, 0), pya.Vector(8 * PX, 0), pya.Vector(0, PY), (NX + 7) // 8, NY))
opt = pya.SaveLayoutOptions(); opt.format = "OASIS"
ly.write(OUT, opt)
# word line + strap pads + rail: one net per row; bit lines: NX; per bit: local node (1 net), floating island (1 net)
print("expect nets=%d" % (NY + NX + 2 * NX * NY))
