# File   : kl_lake_tools.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: KLayout side of the DXF data-lake regression (run_dxf_lake.sh).
#   mode=rewrite  src dst : read the lake and write it again (strict OASIS): the lake must survive a
#                           third-party OASIS round trip with its properties
#   mode=drop     src dst : delete one element carrying DXF_ENT (mutation: db_oasis2dxf must fail)
#   mode=summary  src     : cells, top cells, shapes per layer class
import pya

ly = pya.Layout()
ly.read(src)  # noqa: F821
mode = globals().get("mode", "summary")
if mode == "rewrite":
    o = pya.SaveLayoutOptions()
    o.format = "OASIS"
    o.oasis_strict_mode = True
    o.write_context_info = False
    ly.write(dst, o)  # noqa: F821
    print("KLLAKE rewrite cells=%d" % ly.cells())
elif mode == "drop":
    done = False
    for c in ly.each_cell():
        for li in ly.layer_indexes():
            for s in c.shapes(li).each():
                if s.prop_id and not done:
                    c.shapes(li).erase(s)
                    done = True
                    break
            if done:
                break
        if done:
            break
    ly.write(dst)  # noqa: F821
    print("KLLAKE drop %s" % ("one entity" if done else "nothing"))
else:
    tops = [ly.cell(c).name for c in ly.each_top_cell()]
    n = {}
    for c in ly.each_cell():
        for li in ly.layer_indexes():
            k = "region" if ly.get_info(li).layer < 10000 else "drawing"
            n[k] = n.get(k, 0) + c.shapes(li).size()
    print("KLLAKE summary cells=%d tops=%s region_shapes=%d drawing_shapes=%d" %
          (ly.cells(), ",".join(tops), n.get("region", 0), n.get("drawing", 0)))
