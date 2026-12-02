import pya
def reg(fn):
    o = pya.Layout(); o.read(fn); return pya.Region(o.top_cells()[0].begin_shapes_rec(o.find_layer(1, 0))).merged()
G = reg(g); M = reg(ou); d = int(dd)
R = G.sized(-d)
for nm, X in (("ours-kl", M - R), ("kl-ours", R - M)):
    W = X.sized(-1).sized(1) & X
    ps = sorted(W.each(), key=lambda p: -p.area())[:3]
    print(nm, "wide", W.area(), W.count())
    for p in ps:
        b = p.bbox(); c = b.center(); w = 1500
        print("  piece area=%d bbox=%s" % (p.area(), b))
        box = pya.Region(pya.Box(c.x - w, c.y - w, c.x + w, c.y + w))
        for n2, Q in (("G", G), ("ours", M), ("kl", R)):
            for q in (Q & box).each():
                print("   ", n2, [(v.x - c.x, v.y - c.y) for v in q.each_point_hull()][:30])
