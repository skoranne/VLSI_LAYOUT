import pya, glob, os
exec(open(os.path.join(globals().get("here", "."), "kl_loops.py")).read())
for f in sorted(glob.glob(res + "/L*_id_*.oas")):
    o = pya.Layout(); o.read(f); r = loops_region(o)
    md = max([max(p.bbox().width(), p.bbox().height()) for p in r.each()] or [0])
    print("IDW %s area=%d polys=%d wide1=%d wide2=%d wide4=%d maxdim=%d" % (os.path.basename(f), r.area(), r.count(), r.sized(-1).area(), r.sized(-2).area(), r.sized(-4).area(), md))
