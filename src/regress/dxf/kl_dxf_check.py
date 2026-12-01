# File   : kl_dxf_check.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Independent-reader check of db_dxf2oas with KLayout's DXF importer:
#   klayout -b -r kl_dxf_check.py -rd dxf=IN.dxf -rd oas=OUT.oas -rd tol=2 [-rd map=layers.txt]
# For every DXF layer, KLayout's polygons (closed entities and HATCH regions) and ours are
# compared region-wise after applying the nesting rule on our side (datatype = base + depth:
# R = D0 - (D1 - (D2 - ...))) and KLayout's merge on its side. The XOR, shrunk by `tol` dbu,
# must be empty (differences come only from the two flattenings, each within ~tol).
# Prints "KLDXF layer xor_area residual_area area_ours area_kl" and "KLDXF RESULT PASS|FAIL".
import pya as kdb  # klayout -b embedded Python

tol = int(float(globals().get('tol', '2')))
ly_k = kdb.Layout()
opt = kdb.LoadLayoutOptions()
opt.dxf_dbu = 0.001
opt.dxf_unit = 1.0
opt.dxf_circle_points = 1000000
opt.dxf_circle_accuracy = 0.0005         # um: sagitta of KLayout's own flattening (0.5 dbu)
opt.dxf_polyline_mode = 4                # merge lines (arcs, splines, ellipses) into polygons, auto-close
opt.dxf_keep_layer_names = True
ly_k.read(dxf, opt)
ly_o = kdb.Layout()
ly_o.read(oas)
ok = True
# our layers: (l, d) -> nesting depth groups; match names through the map printed by db_dxf2oas
names = {}
for line in open(map):
    f = line.split()
    if f and f[0] == 'LAYER':
        l, d = f[3].split('/')
        names[f[1]] = (int(l), int(d))
top_k = ly_k.top_cell()
top_o = ly_o.top_cell()
for name, (l, d) in sorted(names.items()):
    ki = None
    for li in ly_k.layer_indexes():
        if ly_k.get_info(li).name == name:
            ki = li
    # KLayout side: every contour (hull and HATCH hole) as its own loop, combined by parity;
    # for loops that do not partially overlap, parity equals the nesting rule
    rk = kdb.Region()
    if ki is not None:
        it = top_k.begin_shapes_rec(ki)
        while not it.at_end():
            sh = it.shape()
            if sh.is_polygon() or sh.is_box() or sh.is_path() or sh.is_simple_polygon():
                poly = sh.polygon.transformed(it.trans())
                rk ^= kdb.Region(kdb.Polygon(list(poly.each_point_hull())))
                for h in range(poly.holes()):
                    rk ^= kdb.Region(kdb.Polygon(list(poly.each_point_hole(h))))
            it.next()
    depth = {}
    for li in ly_o.layer_indexes():
        info = ly_o.get_info(li)
        if info.layer == l and info.datatype >= d:
            depth[info.datatype - d] = kdb.Region(top_o.begin_shapes_rec(li)).merged()
    # R = D0 - (D1 - (D2 - ...)): fold from the deepest level
    acc = kdb.Region()
    for k in sorted(depth, reverse=True):
        acc = depth[k] - acc
    ro = acc
    x = ro ^ rk
    resid = x.sized(-tol)
    print('KLDXF %s xor_area=%d residual_area=%d area_ours=%d area_kl=%d' % (name, x.area(), resid.area(), ro.area(), rk.area()))
    if not resid.is_empty():
        ok = False
print('KLDXF RESULT ' + ('PASS' if ok else 'FAIL'))
