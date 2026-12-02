import pya, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else ".", "kl_ears.py")).read())
exec(open(os.path.join(globals().get("here", "."), "kl_loops.py")).read())
def reg(fn):
    o = pya.Layout(); o.read(fn); return loops_region(o)
G = reg(g); M = reg(ou); d = int(dd); sg = int(globals().get("sgn", "1"))
R = deear(G).sized(-sg * d)
for nm, X in (("ours-kl", M - R), ("kl-ours", R - M)):
    W = X.sized(-1).sized(1) & X
    ps = sorted(W.each(), key=lambda p: -p.area())[:3]
    print(nm, "wide", W.area(), W.count())
    for p in ps:
        b = p.bbox(); c = b.center(); w = int(globals().get("win", "1500"))
        print("  piece area=%d bbox=%s" % (p.area(), b))
        box = pya.Region(pya.Box(c.x - w, c.y - w, c.x + w, c.y + w))
        for n2, Q in (("G", G), ("ours", M), ("kl", R)):
            for q in (Q & box).each():
                print("   ", n2, [(v.x - c.x, v.y - c.y) for v in q.each_point_hull()][:30])
