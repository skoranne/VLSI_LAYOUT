# File   : kl_persian_oas.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: NAME.loops.json (gen_persian.py) -> NAME.oas with KLayout: layer L/0 holds the region
#          D0 - (D1 - (D2 - ...)) of each layer's flattened loops (nesting depth Dk), plus the
#          generator self-check of the flattened area against the exact truth:
#            |A_flat - A_exact| <= perimeter * (tol + 1/2)
#   klayout -b -r kl_persian_oas.py -rd base=DIR/NAME
import pya, json

J = json.load(open(base + '.loops.json'))
T = json.load(open(base + '.truth.json'))
ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell('PERSIAN')
ok = True
for name, L in J['layers'].items():
    by = {}
    for loop, d in zip(L['loops'], L['depth']):
        by.setdefault(d, pya.Region()).insert(pya.Polygon([pya.Point(x, y) for x, y in loop]))
    acc = pya.Region()
    for d in sorted(by, reverse=True):
        acc = by[d].merged() - acc
    top.shapes(ly.layer(L['layer'], 0)).insert(acc)
    t = T['layers'][name]
    bound = t['perimeter'] * (T['tol_dbu'] + 0.5)
    err = acc.area() - t['area']
    good = abs(err) <= bound
    ok &= good
    print('KLPERSIAN %s layer=%d polys=%d area=%d exact=%.1f err=%.1f bound=%.1f %s' %
          (name, L['layer'], acc.count(), acc.area(), t['area'], err, bound, 'OK' if good else 'BAD'))
ly.write(base + '.oas')
print('KLPERSIAN RESULT ' + ('PASS' if ok else 'FAIL'))
