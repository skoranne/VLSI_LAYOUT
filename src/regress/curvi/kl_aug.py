# klayout -b -r kl_aug.py -rd src=IN.oas -rd out=AUG.oas -rd margin=12000
# Copies the flattened layers of IN (datatype 0 kept as is) and adds, for every non-empty layer L/D:
#   B = L+100/D : bbox of L (exact)          F = L+200/D : bbox of L grown by margin dbu (duality frame)
import pya
ly = pya.Layout(); ly.read(src); t = ly.top_cells()[0]
o = pya.Layout(); o.dbu = ly.dbu; oc = o.create_cell("TOP")
m = int(margin)
for li in ly.layer_indexes():
    info = ly.get_info(li); r = pya.Region(t.begin_shapes_rec(li))
    if r.is_empty() or info.layer >= 100: continue
    oc.shapes(o.layer(info.layer, info.datatype)).insert(r)
    b = r.bbox()
    oc.shapes(o.layer(info.layer + 100, info.datatype)).insert(b)
    oc.shapes(o.layer(info.layer + 200, info.datatype)).insert(b.enlarged(m, m))
    print("AUG layer %d/%d polys=%d bbox=%s dbu=%g" % (info.layer, info.datatype, r.count(), b, ly.dbu))
o.write(out)
