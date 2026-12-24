# File   : kl_multigon.py
# Purpose: KLayout compares OUT/case*_flat.oas with the outlines computed with scipy (case*.json, 0.1 dbu):
#          the difference is nowhere wider than the tolerance of 0.5 dbu and the rounding of a vertex.
#   klayout -b -r kl_multigon.py -rd dir=OUT
import glob
import json
import pya as db

worst, bad, n = 0, 0, 0
for f in sorted(glob.glob(dir + '/case*.json')):
    ref = {}
    for r in json.load(open(f)):
        e = ref.setdefault((r[0], r[1], r[2]), db.Region())
        p = db.Polygon([db.Point(x, y) for x, y in r[3]])
        for h in r[4:]:
            p.insert_hole([db.Point(x, y) for x, y in h])
        e.insert(p)
        n += 1
    ly = db.Layout()
    ly.read(f[:-5] + '_flat.oas')
    for (c, l, d), want in ref.items():
        got = db.Region(ly.cell(c).begin_shapes_rec(ly.layer(l, d))).transformed(db.ICplxTrans(10))
        dif = want.merged() ^ got
        k = 0
        while k < 20 and not dif.sized(-k).is_empty():
            k += 1
        worst = max(worst, 2 * k)
        if got.is_empty() or k > 7:
            bad += 1
            print('[FAIL] %s %s %d/%d differs by up to %.1f dbu' % (f, c, l, d, 0.2 * k))
print('[%s] KLayout: %d flattened shapes, difference below %.1f dbu' % ('FAIL' if bad or not n else 'PASS', n, 0.1 * worst))
