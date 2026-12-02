import pya
ly = pya.Layout(); ly.read(aug); t = ly.top_cells()[0]; dbu = ly.dbu
A = pya.Region(t.begin_shapes_rec(ly.find_layer(int(L), 0))).merged()
o = pya.Layout(); o.read(ours); M = pya.Region(o.top_cells()[0].begin_shapes_rec(o.find_layer(1, 0))).merged()
d = int(round(float(ds) / dbu))
R = {"g": A.sized(d), "s": A.sized(-d), "ou": A.sized(d).sized(-d), "uo": A.sized(-d).sized(d)}[op]
for nm, X in (("ours-kl", M - R), ("kl-ours", R - M)):
    W = X.sized(-1).sized(1) & X      # pieces wider than 2 dbu
    ps = sorted(W.each(), key=lambda p: -p.area())[:6]
    print(nm, "wide area", W.area(), "pieces", W.count())
    for p in ps:
        b = p.bbox(); c = b.center()
        # nearest vertex of A to the piece centre, and the turning angle there
        print("   piece area=%d bbox=%s centre=(%d,%d) r=%.0f" % (p.area(), b, c.x, c.y, (c.x**2 + c.y**2) ** 0.5))
