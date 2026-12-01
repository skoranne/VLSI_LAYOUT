# KLayout (Python): read a DEF with LEFs, a layer map and library GDS through KLayout's own
# LEF/DEF reader, write GDS. Independent check that a DEF written by db_oasis2def is valid and
# means the same as the original (its GDS must XOR to zero against the flow's KLayout GDS).
#   klayout -b -r kl_def2gds.py -rd def=X.def -rd lefs=a.lef,b.lef -rd map=sky130A.map -rd gds=lib.gds[,macro.gds...] -rd out=X.gds
import gzip
import re
import pya

g = globals()


def lef_origins(paths):
    """MACRO name (and its FOREIGN cell name) -> LEF ORIGIN (x, y) in microns, for ORIGIN != 0."""
    out = {}
    for p in paths:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt", errors="replace") as f:
            name, foreign = None, None
            for line in f:
                t = line.split()
                if not t:
                    continue
                if t[0] == "MACRO" and len(t) > 1:
                    name, foreign = t[1], None
                elif name and t[0] == "FOREIGN" and len(t) > 1:
                    foreign = t[1]
                elif name and t[0] == "ORIGIN" and len(t) >= 3:
                    x, y = float(t[1]), float(t[2])
                    if x != 0.0 or y != 0.0:
                        out[name] = (x, y)
                        if foreign:
                            out[foreign] = (x, y)
                elif name and t[0] == "END" and len(t) > 1 and t[1] == name:
                    if foreign and name in out:
                        out[foreign] = out[name]
                    name = None
    return out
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
# KLayout's DEF reader ignores the LEF macro ORIGIN: it puts the cell origin of a component at
# the DEF placement point (after the orientation), as if ORIGIN were 0 0. By the LEF manual the
# macro's lower-left corner (-ORIGIN in cell coordinates) is at the placement point, so the cell
# origin belongs at the point plus ORIGIN turned with the placement; the flow's own GDS agrees
# (iic-audiodac-v1: audiodac_drv, ORIGIN -1.46 -9.80, sits at (1728.54, 2940.20), not at the DEF
# point (1730, 2950)). Correct those placements so the reference means what the DEF means.
# Only placements (made by the DEF reader, before the library is read) of cells whose content
# comes from a library / macro GDS, whose origin is the macro origin, are moved.
origins = {k: v for k, v in lef_origins(cfg.lef_files).items() if k in names}
nfix = 0
if origins:
    todo = []
    for c in ly.each_cell():
        for inst in c.each_inst():
            if inst.cell.name in origins:
                todo.append(inst)
    for inst in todo:
        o = origins[inst.cell.name]
        t = inst.trans
        v = pya.Trans(t.rot, t.is_mirror()) * pya.Vector(int(round(o[0] / ly.dbu)), int(round(o[1] / ly.dbu)))
        inst.trans = pya.Trans(t.rot, t.is_mirror(), t.disp + v)
        nfix += 1
if nfix:
    print("LEF ORIGIN applied to %d placements (%s)" % (nfix, ", ".join(sorted(k for k in origins if ly.has_cell(k)))))
opt2 = pya.LoadLayoutOptions()
opt2.cell_conflict_resolution = pya.LoadLayoutOptions.CellConflictResolution.AddToCell
for gf in gdss:
    ly.read(gf, opt2)
ly.write(g["out"])
top = ly.top_cells()
print("read %s: %d top cells, %d cells -> %s" % (g["def"], len(top), ly.cells(), g["out"]))
