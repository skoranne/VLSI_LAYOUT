# File   : kl_persian_check.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: KLayout ground truth for run_persian.sh on one design.
#   klayout -b -r kl_persian_check.py -rd base=DIR/NAME -rd res=RESDIR -rd pairs="1:2 3:4 ..." -rd tol=2
# Checks
#   DXFREAD L : db_dxf2oas loops (NAME.dxf.oas, datatype = depth, folded D0-(D1-...)) vs the
#               independent flattening NAME.oas: XOR within tol+1 (two chord flattenings)
#   MPDXF   L : MAGPARSER's DXF-loaded layer (RES/dxf_L.oas) == db_dxf2oas region exactly
#   <src> OP La Lb : MAGPARSER Booleans (RES/<src>_La_Lb_<op>.oas, src = dxf|oas) vs KLayout's on
#               the same input region, XOR residual after sizing by -tol must be empty
# Prints one line per check and "KLPERSIAN_CHECK RESULT PASS|FAIL".
import pya, os

tol = int(float(globals().get('tol', '2')))


def regions(path):
    ly = pya.Layout(); ly.read(path)
    out = {}
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        r = pya.Region()
        for t in ly.top_cells():
            r += pya.Region(t.begin_shapes_rec(li))
        out.setdefault(info.layer, {})[info.datatype] = r.merged()
    return out


def fold(dd):
    acc = pya.Region()
    for k in sorted(dd, reverse=True):
        acc = dd[k] - acc
    return acc


def first(path):
    if not os.path.exists(path):
        return None
    R = regions(path)
    acc = pya.Region()
    for l in R.values():
        for r in l.values():
            acc += r
    return acc.merged()


ok = True


def report(tag, got, want, t):
    global ok
    if got is None:
        print('KLPERSIAN_CHECK %s MISSING' % tag); ok = False; return
    x = got ^ want
    resid = x.sized(-t) if t > 0 else x
    good = resid.is_empty()
    ok &= good
    print('KLPERSIAN_CHECK %-22s xor_area=%d residual_area=%d area_mp=%d area_kl=%d %s' %
          (tag, x.area(), resid.area(), got.area(), want.area(), 'OK' if good else 'BAD'))


O = {l: fold(d) for l, d in regions(base + '.oas').items()}
D = {l: fold(d) for l, d in regions(base + '.dxf.oas').items()}
for l in sorted(O):
    report('DXFREAD L%d' % l, D.get(l, pya.Region()), O[l], tol + 1)
    report('MPDXF L%d' % l, first(os.path.join(res, 'dxf_L%d.oas' % l)), D.get(l, pya.Region()), 0)
for p in pairs.split():
    la, lb = (int(v) for v in p.split(':'))
    for src, S in (('dxf', D), ('oas', O)):
        A, B = S.get(la, pya.Region()), S.get(lb, pya.Region())
        for op, w in (('or', A + B), ('and', A & B), ('not', A - B), ('xor', A ^ B)):
            report('%s %s %d %d' % (src, op.upper(), la, lb),
                   first(os.path.join(res, '%s_%d_%d_%s.oas' % (src, la, lb, op))), w, tol)
print('KLPERSIAN_CHECK RESULT ' + ('PASS' if ok else 'FAIL'))
