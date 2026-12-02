# File   : kl_keyhole_check.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: KLayout ground truth for keyholed polygons (db_keyhole_test --oas DIR, db_dxf2oas
#          --keyhole). For every file: region(K) XOR (D0 - (D1 - (D2 - ...))) must be empty,
#          where K holds the keyholed polygons and D<d> the input loops of nesting depth d.
#   klayout -b -r kl_keyhole_check.py -rd files="a.oas b.oas" [-rd kl=1/0] [-rd dl=2]
#   klayout -b -r kl_keyhole_check.py -rd files=K.oas -rd dfile=NEST.oas   (db_dxf2oas: L/b vs L/b+depth)
import pya

files = files.split()            # noqa: F821  (set by -rd)
kl = globals().get("kl", "1/0")
dl = int(globals().get("dl", "2"))
dfile = globals().get("dfile", "")
kl_l, kl_d = (int(v) for v in kl.split("/"))
bad = 0


def depth_regions(ly, top, layer):
    regs = {}
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        if info.layer == layer:
            regs[info.datatype] = pya.Region(top.begin_shapes_rec(li))
    return regs


def check(name, K, R):
    global bad
    X = K ^ R
    ok = X.is_empty()
    bad += 0 if ok else 1
    print("KLKEYHOLE %s polys=%d area_keyhole=%d area_nested=%d xor=%d %s"
          % (name, K.count(), K.area(), R.area(), X.count(), "PASS" if ok else "FAIL"))


def nested(regs):
    R = pya.Region()
    for d in sorted(regs, reverse=True):
        R = regs[d] - R
    return R


for f in files:
    ly = pya.Layout()
    ly.read(f)
    top = ly.top_cell()
    if dfile:   # db_dxf2oas: every layer L/b of f against L/(b + depth) of dfile
        ld = pya.Layout()
        ld.read(dfile)
        for li in ly.layer_indexes():
            info = ly.get_info(li)
            regs = {}
            for lj in ld.layer_indexes():
                dj = ld.get_info(lj)
                if dj.layer == info.layer and dj.datatype >= info.datatype:
                    regs[dj.datatype - info.datatype] = pya.Region(ld.top_cell().begin_shapes_rec(lj))
            check("%s:%d/%d" % (f.split("/")[-1], info.layer, info.datatype),
                  pya.Region(top.begin_shapes_rec(li)), nested(regs))
        continue
    ki = ly.find_layer(kl_l, kl_d)
    K = pya.Region(top.begin_shapes_rec(ki)) if ki is not None else pya.Region()
    check(f.split("/")[-1], K, nested(depth_regions(ly, top, dl)))
print("KLKEYHOLE RESULT failures=%d" % bad)
