# like kl_aug.py but renumbers: the k-th selected layer (sel="66/20,65/20,...") becomes k/0
import pya
ly = pya.Layout(); ly.read(src); t = ly.top_cells()[0]
o = pya.Layout(); o.dbu = ly.dbu; oc = o.create_cell("TOP"); m = int(margin)
for k, s in enumerate(sel.split(","), 1):
    l, d = [int(v) for v in s.split("/")]; li = ly.find_layer(l, d)
    if li is None: continue
    r = pya.Region(t.begin_shapes_rec(li))
    if r.is_empty(): continue
    oc.shapes(o.layer(k, 0)).insert(r); b = r.bbox()
    oc.shapes(o.layer(k + 100, 0)).insert(b); oc.shapes(o.layer(k + 200, 0)).insert(b.enlarged(m, m))
    print("AUG layer %d/0 polys=%d bbox=%s src=%s" % (k, r.count(), b, s))
o.write(out)
