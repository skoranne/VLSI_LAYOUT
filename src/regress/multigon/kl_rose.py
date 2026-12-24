# File   : kl_rose.py
# Purpose: KLayout checks of run_multigon.sh.
#   mode=rose      CTR read rose.oas (MULTIGON): what it computed against KLayout from scipy's outlines
#   mode=rational  curves.oas as polygons (flat.oas) against poly.oas
import json
import re
import pya as db


def report(ok, text):
    print('[%s] %s' % ('PASS' if ok else 'FAIL', text))


def layers(path):
    ly = db.Layout()
    ly.read(path)
    out = {}
    for li in ly.layer_indexes():
        r = db.Region()
        for t in ly.top_cells():
            r += db.Region(t.begin_shapes_rec(li))
        out[ly.get_info(li).layer] = r.merged()
    return out


def one(name):
    r = layers(dir + '/' + name + '.oas')
    return r.get(1, db.Region())


def width(d, most):
    """Twice the undersize at which a difference is gone; most + 1 when it is not."""
    lo, hi = -1, most + 1
    while hi - lo > 1:
        k = (lo + hi) // 2
        if d.sized(-k).is_empty():
            hi = k
        else:
            lo = k
    return 2 * hi


def rational():
    a, b = layers('flat.oas'), layers('poly.oas')
    worst = max(width(a[l] ^ b[l], 5) for l in b)
    log = open('curves.log').read()
    kinds = [sum(map(int, re.findall(k + r'=(\d+)', log))) for k in ('lines', 'bezier', 'periodic')]
    report(set(a) == set(b) and len(b) > 5 and worst <= 4 and kinds[1] > 0,
           '%s: %d layers as lines (%d sections), Beziers (%d) and B-splines (%d) equal the polylines within %d dbu' % (name, len(b), *kinds, worst))


def rose():
    ref = {1: db.Region(), 2: db.Region()}
    for r in json.load(open(dir + '/rose_ref.json')):
        p = db.Polygon([db.Point(x, y) for x, y in r[1]])
        for h in r[2:]:                                  # not all holes at the end: there are islands in them
            p.insert_hole([db.Point(x, y) for x, y in h])
        ref[r[0]].insert(p)
    up = db.ICplxTrans(10)                               # the outlines are in 0.1 dbu
    mask, target = (ref[l].merged() for l in (1, 2))
    here = db.Region(db.Box(0, 0, 200000, 200000))       # the first rose, at the origin
    flat = one('rose_flat')
    k = width((flat.transformed(up) & here) ^ mask, 12)
    report(k <= 13, 'polygons of the mask and scipy differ by at most %.1f dbu' % (0.1 * k))
    w, w2 = one('rose_epe').transformed(up) & here, target - mask       # both edges, and the rounding of the result
    k = width(w ^ w2, 30)
    report(k <= 30 and w.count() > 50, 'target without mask, %d polygons: CTR on MULTIGONs and scipy + KLayout differ by at most %.1f dbu' % (w.count(), 0.1 * k))
    # An opening depends on the edges of the polygon, not only on the curve, so the polygons are the reference; on a
    # grid 100 times finer, on which KLayout's sizing is exact enough (../wafer_ilt/README.md).  One rose.
    box, fine = db.Box(200000, 0, 400000, 200000), db.ICplxTrans(100)
    m = (flat & db.Region(db.Box(19800, 0, 40200, 20000))).transformed(fine)
    d = (one('rose_w').transformed(up) ^ m.sized(-4400).sized(4400).transformed(db.ICplxTrans(0.1))) & db.Region(box)
    k = d.sized(-15).count()
    report(k <= 20, 'opening of 88 dbu: CTR and KLayout differ by more than 3 dbu at %d places' % k)
    n = {}
    for k in ('width', 'space', 'area', 'hole', 'lost'):
        a, b = one('rose_' + k), one('rose_poly_' + k)
        n[k] = (a.count(), b.count(), a.interacting(b.sized(2)).count())
    report(all(v == (2, 2, 2) for v in n.values()), 'planted violations found, once per test tile and nowhere else: ' + ', '.join('%s %d' % (k, v[0]) for k, v in n.items())
           + ('' if all(v == (2, 2, 2) for v in n.values()) else ' (curves, polylines, common) %s' % n))


rational() if mode == 'rational' else rose()
