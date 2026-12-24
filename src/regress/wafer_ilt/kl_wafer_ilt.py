"""KLayout check of the wafer_ilt run (run_wafer_ilt.sh): -rd dir=DIR

  * the numbers of ISOOUT lines: polygons and area of the mask and target of the whole chip, from the cells
  * opening and closing of the mask in windows of the chip, flat, against the expanded results
  * the violations: each planted one in every monitor tile, and nothing else
"""
import json
import re
import pya

D = dir                                                                     # noqa: F821 (-rd)
info = json.load(open(D + '/chip.json'))
bad = 0


def report(ok, text):
    global bad
    bad += not ok
    print('[%s] %s' % ('PASS' if ok else 'FAIL', text))


out = {}
for log in ('mrc.log', 'clear.log'):
    for m in re.finditer(r'ISOOUT \w+:(\S+) polygons=(\d+) chip=(\d+) area_um2=\s*(\S+) chip_um2=\s*(\S+)', open(D + '/' + log).read()):
        out[m[1]] = (int(m[2]), int(m[3]), float(m[4]), float(m[5]))


def load(name):
    ly = pya.Layout()
    ly.read('%s/%s.oas' % (D, name))
    return ly


chip = load('chip')
top = chip.top_cell()
times = {}
for i in top.each_inst():
    times[i.cell.name] = times.get(i.cell.name, 0) + max(1, i.na) * max(1, i.nb)
report(sum(times.values()) == info['placements'], '%d placements' % info['placements'])
for name, layer in (('1:0', 1), ('2:0', 2)):
    n = a = 0
    for c in chip.each_cell():
        r = pya.Region(c.shapes(chip.layer(layer, 0))).merged()
        k = 1 if c.name == top.name else times[c.name]
        n += k * r.count(); a += k * r.area() * 1e-6
    e = out.get(name, (0, 0, 0, 0))
    report(e[1] == n and abs(e[3] - a) <= 1e-6 * a, 'layer %s: %d polygons, %.6g um2 in the chip (MAGPARSER %d, %.6g)' % (name, n, a, e[1], e[3]))
for kind in info['planted']:
    n = info['planted'][kind]
    r = load('m_' + kind)
    cells = [c.name for c in r.each_cell() if not c.shapes(r.layer(1, 0)).is_empty()]
    e = out.get(kind, (0, 0, 0, 0))
    report(n > 0 and e[1] == n and len(cells) == 1 and cells[0].endswith('MRC_TEST'),
           '%s: %d violations in the chip, %d planted (%s)' % (kind, e[1], n, ' '.join(cells)))

# windows: opening and closing of the mask by KLayout on a grid K times finer. At a tip of a few dbu the
# mode-2 corner depends on the direction of edges a few dbu long, so a small part of the vertices may
# differ, by no more than a square corner sticks out of a round one, d (sqrt(2) - 1) = 18; the rest agrees
# within TOL. Around a monitor tile, a frame and some places of the ornament
W, d, K, TOL, TIP = 40000, 44, 256, 2, 20
pitch = int(round(info['tile_um'] * 4000))
size = int(round(info['chip_mm'] * 4e6))
at = [(0.5, 0.3), (0.3, 0.035), (0.5, 0.5), (0.5, 0.71), (0.12, 0.12), (0.56 / 2 + 0.5, 0.5), (0.5, 0.0077), (0.93, 0.31)]
res = {'open': load('m_open'), 'close': load('m_close')}
for u, v in at:
    x, y = int(u * size) // pitch * pitch, int(v * size) // pitch * pitch
    b = pya.Box(x - W // 2, y - W // 2, x + W // 2, y + W // 2)

    def cut(ly, m=0):
        w = pya.Box(b.left - m, b.bottom - m, b.right + m, b.top + m)
        return pya.Region(ly.top_cell().begin_shapes_rec_touching(ly.layer(1, 0), w)) & pya.Region(w)
    fine = pya.ICplxTrans(K)
    mask = cut(chip, 1000).moved(-x, -y).transformed(fine)
    box = pya.Region(pya.Box(-W // 2 * K, -W // 2 * K, W // 2 * K, W // 2 * K))
    text, ok = [], not mask.is_empty()
    points = sum(p.num_points() for p in (mask & box).each())
    for name, s in (('open', -d), ('close', d)):
        want = mask.sized(K * s, 2).sized(-K * s, 2) & box
        have = cut(res[name]).moved(-x, -y).transformed(fine)
        # how far one goes outside the other (not a shrunk XOR: that leaves artefacts of thin slivers)
        n = [((have - want.sized(t * K, 2)) + (want - have.sized(t * K, 2))).count() for t in (TOL, TIP)]
        ok = ok and n[0] <= 0.005 * points and n[1] == 0
        text.append('%s %d over %d dbu, %d over %d' % (name, n[0], TOL, n[1], TIP))
    report(ok, 'window (%d, %d) um: %d vertices; %s' % (b.left // 1000, b.bottom // 1000, points, ', '.join(text)))
print('== wafer_ilt: %d failure(s) ==' % bad)
