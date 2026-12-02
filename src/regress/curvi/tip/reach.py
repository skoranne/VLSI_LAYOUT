import pya
o = pya.Layout(); o.read("g.oas"); r = pya.Region(o.top_cells()[0].begin_shapes_rec(o.find_layer(1, 0))).merged()
i = pya.Layout(); i.read("tips.oas"); a = pya.Region(i.top_cells()[0].begin_shapes_rec(i.find_layer(1, 0)))
ang = [10, 20, 30, 45, 60, 80, 89, 91, 100, 120]
for k, p in enumerate(sorted(r.each(), key=lambda p: p.bbox().center().y)):
    q = sorted(a.each(), key=lambda p: p.bbox().center().y)[k]
    print("TIP a=%d our_reach=%d our_area_add=%d" % (ang[k], p.bbox().right, p.area() - q.area()))
