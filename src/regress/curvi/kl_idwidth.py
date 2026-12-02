import pya, glob, os
for f in sorted(glob.glob(res + "/L*_id_*.oas")):
    o = pya.Layout(); o.read(f); li = o.find_layer(1, 0); r = pya.Region()
    if li is not None:
        for c in o.top_cells(): r.insert(pya.Region(c.begin_shapes_rec(li)))
    r.merge()
    md = max([max(p.bbox().width(), p.bbox().height()) for p in r.each()] or [0])
    print("IDW %s area=%d polys=%d wide1=%d wide2=%d wide4=%d maxdim=%d" % (os.path.basename(f), r.area(), r.count(), r.sized(-1).area(), r.sized(-2).area(), r.sized(-4).area(), md))
