#!/usr/bin/env python3
"""`decl isodesign` against `decl design` on random placements: the results must be the same region.

    test_iso.py make DIR        (in KLayout)  DIR/iso.oas
    test_iso.py check DIR       (in KLayout)  compares DIR/iso_*.oas with DIR/flat_*.oas
The placements are crowded in the lower left corner and far apart elsewhere, in all eight orientations,
some inside or beside shapes of the top cell and of a cell in between, some under a large ring.
"""
import random
import sys
try:
    import pya as db                                 # in KLayout; before klayout.db, which breaks 0.27
except ImportError:
    import klayout.db as db

OPS = ('or', 'open', 'close', 'far', 'not')


def make(d):
    rnd = random.Random(7)
    ly = db.Layout()
    ly.dbu = 0.001
    l1, l2 = ly.layer(1, 0), ly.layer(2, 0)
    top, mid = ly.create_cell('TOP'), ly.create_cell('MID')
    cells = []
    for i in range(4):
        c = ly.create_cell('A%d' % i)
        for l in (l1, l2):
            for _ in range(5):
                x, y = rnd.randrange(800), rnd.randrange(800)
                p = [db.Point(x + rnd.randrange(-300, 300), y + rnd.randrange(-300, 300)) for _ in range(5)]
                c.shapes(l).insert(db.Polygon(p))
        cells.append(c)

    def put(t, c, x, y, **k):
        a = [c.cell_index(), db.Trans(rnd.randrange(4), rnd.random() < 0.5, x, y)]
        if k:
            a += [db.Vector(k['p'], 0), db.Vector(0, k['p']), k['n'], k['n']]
        t.insert(db.CellInstArray(*a))
    for c in cells:
        for _ in range(12):
            put(mid, c, rnd.randrange(40000), rnd.randrange(40000))          # some meet
        put(mid, c, rnd.randrange(50000, 90000), rnd.randrange(50000, 60000), p=2500, n=6)
        put(top, c, 200000 + 40000 * cells.index(c), 0, p=9000, n=4)
        put(top, c, 200000 + 40000 * cells.index(c), 50000, p=1900 + 40 * cells.index(c), n=9)
    mid.shapes(l1).insert(db.Box(0, 20000, 40000, 20050))
    mid.shapes(l2).insert(db.Polygon([db.Point(60000, 50000), db.Point(90000, 72000), db.Point(90000, 72100)]))
    top.insert(db.CellInstArray(mid.cell_index(), db.Trans(0, 0)))
    top.insert(db.CellInstArray(mid.cell_index(), db.Trans(1, True, 0, 100000)))
    ring = db.Region(db.Box(195000, -5000, 260000, 48000)) - db.Region(db.Box(205000, 5000, 255000, 40000))
    for p in ring.each():
        top.shapes(l2).insert(p)
    ly.write(d + '/iso.oas')


def check(d):
    bad = 0
    for op in OPS:
        r = []
        for k in ('flat', 'iso'):
            ly = db.Layout()
            ly.read('%s/%s_%s.oas' % (d, k, op))
            r.append(db.Region(ly.top_cell().begin_shapes_rec(ly.layer(1, 0))).merged())
        x = r[0] ^ r[1]
        ok = x.is_empty() and not r[0].is_empty()
        bad += not ok
        print('[%s] isodesign %s: %d polygons, difference %d' % ('PASS' if ok else 'FAIL', op, r[0].count(), x.count()))
    sys.exit(bad)


if __name__ == '__main__' or 'mode' in globals():
    a = [mode, dir] if 'mode' in globals() else sys.argv[1:]                 # noqa: F821 (-rd of KLayout)
    (make if a[0] == 'make' else check)(a[1])
