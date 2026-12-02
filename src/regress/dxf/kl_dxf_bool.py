# File   : kl_dxf_bool.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: KLayout ground truth for MAGPARSER on DXF designs (run_dxf_engine.sh):
#   klayout -b -r kl_dxf_bool.py -rd a=A.oas -rd al=L -rd b=B.oas -rd bl=L -rd res=R.oas -rd tol=2 [-rd ad=D -rd bd=D]
# A.oas / B.oas are db_dxf2oas outputs (datatype = depth): region = D0 - (D1 - (D2 - ...)).
# R.oas holds MAGPARSER's results on layers 10 A, 11 B, 12 OR, 13 AND, 14 A NOT B, 15 XOR.
# A/B must match exactly (integer loops, no rounding); Booleans within `tol` dbu (both tools
# round intersection points). Prints "KLDXFBOOL op xor_area residual_area area_mp area_kl".
import pya

tol = int(float(globals().get('tol', '2')))


def region(ly, li):
    r = pya.Region()
    for t in ly.top_cells():
        r += pya.Region(t.begin_shapes_rec(li))
    return r.merged()


def fold(path, l, dsel=None):
    ly = pya.Layout(); ly.read(path)
    dep = {}
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        if dsel is not None and info.datatype != int(dsel):
            continue
        if info.layer == int(l):
            dep[info.datatype] = region(ly, li)
    acc = pya.Region()
    for k in sorted(dep, reverse=True):
        acc = dep[k] - acc
    return acc


# ad / bd: use exactly that datatype (ordinary layouts: other datatypes are other layers, not
# nesting depths)
A = fold(a, al, globals().get('ad'))
B = fold(b, bl, globals().get('bd')) if b else pya.Region()
lr = pya.Layout(); lr.read(res)
got = {}
for li in lr.layer_indexes():
    got[lr.get_info(li).layer] = region(lr, li)
want = {10: (A, 0), 11: (B, 0), 12: (A + B, tol), 13: (A & B, tol), 14: (A - B, tol), 15: (A ^ B, tol)}
names = {10: 'A', 11: 'B', 12: 'OR', 13: 'AND', 14: 'NOT', 15: 'XOR'}
ok = True
for k, (w, t) in want.items():
    if k not in got and w.is_empty():
        g = pya.Region()
    elif k not in got:
        if not b and k != 10:
            continue
        g = pya.Region()
    else:
        g = got[k]
    x = g ^ w
    resid = x.sized(-t) if t > 0 else x
    print('KLDXFBOOL %s xor_area=%d residual_area=%d area_mp=%d area_kl=%d' % (names[k], x.area(), resid.area(), g.area(), w.area()))
    if not resid.is_empty():
        ok = False
print('KLDXFBOOL RESULT ' + ('PASS' if ok else 'FAIL'))
