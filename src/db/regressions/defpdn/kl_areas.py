# KLayout (Python): merged area per layer of a layout, one line "L<layer>_D<datatype> <area in dbu^2>".
#   klayout -b -r kl_areas.py -rd inp=X.oas
import pya

ly = pya.Layout()
ly.read(globals()["inp"])
tops = list(ly.top_cells())
top = tops[0] if len(tops) == 1 else max(tops, key=lambda c: c.child_instances())
for i in ly.layer_indexes():
    r = pya.Region(top.begin_shapes_rec(i))
    if not r.is_empty():
        info = ly.get_info(i)
        print("L%d_D%d %d" % (info.layer, info.datatype, r.merged().area()))
