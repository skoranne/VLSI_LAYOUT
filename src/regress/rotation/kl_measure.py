# KLayout ground truth for the rotation regression: per layer of the flattened top cell, the
# merged region's polygon count, holes, vertices (hull + hole points), area and perimeter.
#   klayout -b -r kl_measure.py -rd f=FILE.oas [-rd layers=68/20,67/20]
# Prints  KLMEASURE file=F layer=L/D polygons= holes= vertices= area= perimeter= time=
# Merged semantics as MAGPARSER `exec measure`: shapes that touch only in a point are different
# polygons (Region.merged(min_coherence=True)).
import pya, time, os

ly = pya.Layout()
t0 = time.time()
ly.read(f)
top = ly.top_cell()
want = None
if globals().get("layers", ""):
    want = set(tuple(int(v) for v in s.split("/")) for s in layers.split(","))
print("KLREAD file=%s top=%s %.1fs" % (os.path.basename(f), top.name, time.time() - t0), flush=True)
def emit(name, m, t1):
    npoly = holes = verts = 0
    for p in m.each():
        npoly += 1
        h = p.holes()
        holes += h
        verts += p.num_points_hull()
        for k in range(h):
            verts += p.num_points_hole(k)
    print("KLMEASURE file=%s layer=%s polygons=%d holes=%d vertices=%d area=%d perimeter=%d time=%.1f" %
          (os.path.basename(f), name, npoly, holes, verts, m.area(), m.perimeter(), time.time() - t1), flush=True)

def region(l, d):
    li = ly.find_layer(l, d)
    r = pya.Region() if li is None else pya.Region(top.begin_shapes_rec(li))
    r.merged_semantics = True
    return r

for li in ly.layer_indexes():
    info = ly.get_info(li)
    if want is not None and (info.layer, info.datatype) not in want:
        continue
    t1 = time.time()
    r = pya.Region(top.begin_shapes_rec(li))
    if r.is_empty():
        continue
    r.merged_semantics = True
    emit("%d/%d" % (info.layer, info.datatype), r.merged(True, 0), t1)

# derived layers of rot_ops.ctr.in (-rd derived=1); same names as the CTR. Sizes in dbu.
if globals().get("derived", "0") == "1":
    B, A, C, M1, M2 = region(65, 20), region(66, 20), region(67, 20), region(68, 20), region(69, 20)
    li = ly.find_layer(67, 20)
    Craw = pya.Region() if li is None else pya.Region(top.begin_shapes_rec(li))
    g, d_shrink = int(round(0.05 / ly.dbu)), int(round(0.03 / ly.dbu))
    R = {}
    R["and"] = A & B
    R["and2"] = R["and"]
    R["not"] = B - A
    R["not_at"] = R["not_tilde"] = R["framenot"] = R["not"]
    R["or"] = A + C
    R["or_ab"] = A + B
    R["xor"] = A ^ B
    R["xor_named"] = R["xor"]
    R["m1m2"] = M1 & M2
    R["selfand"] = Craw.merged(True, 1)            # covered by two or more input shapes
    R["grow"] = M1.sized(g)
    R["shrink"] = M1.sized(-d_shrink)
    R["size_p"] = R["grow"]
    R["size_n"] = R["shrink"]
    R["close"] = R["grow"].sized(-g)
    R["open"] = R["shrink"].sized(d_shrink)
    R["id_xorself"] = A ^ A
    R["id_sym"] = (R["or_ab"] - R["and"]) ^ R["xor"]
    R["id_xornamed"] = R["id_and2"] = R["id_framenot"] = R["id_notat"] = R["id_nottilde"] = pya.Region()
    R["id_notand"] = (B - R["and"]) ^ R["not"]
    R["id_grow"] = M1 - R["grow"]
    R["id_shrink"] = R["shrink"] - M1
    R["id_close"] = M1 - R["close"]
    R["id_open"] = R["open"] - M1
    R["id_sizep"] = R["id_sizen"] = pya.Region()
    for name, reg in R.items():
        t1 = time.time()
        reg.merged_semantics = True
        emit(name, reg.merged(True, 0), t1)
