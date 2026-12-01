# KLayout (Python): read a DEF with LEFs, a layer map and library GDS through KLayout's own
# LEF/DEF reader, write GDS. Independent check that a DEF written by db_oasis2def is valid and
# means the same as the original (its GDS must XOR to zero against the flow's KLayout GDS).
#   klayout -b -r kl_def2gds.py -rd def=X.def -rd lefs=a.lef,b.lef -rd map=sky130A.map -rd gds=lib.gds[,macro.gds...] -rd out=X.gds
import pya

g = globals()
opt = pya.LoadLayoutOptions()
cfg = opt.lefdef_config
cfg.map_file = g["map"]
cfg.lef_files = [x for x in g["lefs"].split(",") if x]
cfg.read_lef_with_def = False
cfg.dbu = 0.001
ly = pya.Layout()
ly.read(g["def"], opt)
# as LibreLane's stream_out.py: empty the macro cells that the library has, then read the
# library into the same layout, adding its content to those cells
gdss = [x for x in g["gds"].split(",") if x]          # several library / macro GDS files allowed
names = set()
for gf in gdss:
    lib = pya.Layout()
    lib.read(gf)
    names |= set(c.name for c in lib.each_cell())
for c in ly.each_cell():
    if c.name in names:
        c.clear()
opt2 = pya.LoadLayoutOptions()
opt2.cell_conflict_resolution = pya.LoadLayoutOptions.CellConflictResolution.AddToCell
for gf in gdss:
    ly.read(gf, opt2)
ly.write(g["out"])
top = ly.top_cells()
print("read %s: %d top cells, %d cells -> %s" % (g["def"], len(top), ly.cells(), g["out"]))
