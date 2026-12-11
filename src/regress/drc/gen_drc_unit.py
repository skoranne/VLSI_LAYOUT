#!/usr/bin/env python3
"""One violation per sky130 BEOL rule and a clean twin, for the MAGPARSER-vs-KLayout DRC regression.

  gen_drc_unit.py out.gds [--cases out.json]

Every case sits in its own 20 um slot (slots are 40 um apart, so cases cannot interact). The "bad"
instance misses the rule by one 5 nm grid step (or by one dbu for the off-grid rules); the "ok"
twin meets it exactly. The JSON sidecar lists each case: rule id, kind (bad/ok), slot box (um).
run_drc.py checks that KLayout and MAGPARSER agree on every marker, that every bad slot carries a
marker of its rule and that no ok slot does."""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gdsw import write_gds

LAY = dict(li1=(67, 20), licon=(66, 44), mcon=(67, 44), met1=(68, 20), via=(68, 44), met2=(69, 20),
           via2=(69, 44), met3=(70, 20), via3=(70, 44), met4=(71, 20), via4=(71, 44), met5=(72, 20))
# metal: (min width, min space, huge space or None, min area um^2, min hole um^2 or None)
MET = dict(li1=(170, 170, None, 0.0561, None), met1=(140, 140, 280, 0.083, 0.14), met2=(140, 140, 280, 0.0676, 0.14),
           met3=(300, 300, 400, 0.240, 0.2), met4=(300, 300, 400, 0.240, 0.2), met5=(1600, 1600, None, 4.0, 0.14))
MET_RULE = dict(li1=('li.1', 'li.3', None, 'li.6', None), met1=('m1.1', 'm1.2', 'm1.3ab', 'm1.6', 'm1.7'),
                met2=('m2.1', 'm2.2', 'm2.3ab', 'm2.6', 'm2.7'), met3=('m3.1', 'm3.2', 'm3.3cd', 'm3.6', 'm3.7'),
                met4=('m4.1', 'm4.2', 'm4.5ab', 'm4.4a', 'm4.7'), met5=('m5.1', 'm5.2', None, 'm5.4', 'm5.7'))
# cut: size, space, lower metal, upper metal, rules (width, maxlen, space, nonrect)
CUT = dict(mcon=(170, 190, 'li1', 'met1', 'ct.1_a', 'ct.1_b', 'ct.2', 'ct.1'),
           via=(150, 170, 'met1', 'met2', 'via.1a_a', 'via.1a_b', 'via.2', 'via.1a'),
           via2=(200, 200, 'met2', 'met3', 'via2.1a_a', 'via2.1a_b', 'via2.2', 'via2.1a'),
           via3=(200, 200, 'met3', 'met4', 'via3.1_a', 'via3.1_b', 'via3.2', 'via3.1'),
           via4=(800, 800, 'met4', 'met5', 'via4.1_a', 'via4.1_b', 'via4.2', 'via4.1'))
# enclosure rules: (rule, metal, cut, enclosure dbu)
ENC = [('791_m1.4', 'met1', 'mcon', 30), ('via.4a', 'met1', 'via', 55), ('m2.4', 'met2', 'via', 55),
       ('via2.4', 'met2', 'via2', 40), ('m3.4', 'met3', 'via2', 65), ('via3.4', 'met3', 'via3', 60),
       ('m4.3', 'met4', 'via3', 65), ('via4.4', 'met4', 'via4', 190), ('m5.3', 'met5', 'via4', 310)]
# two adjacent sides: (rule, metal, cut, enclosure dbu); the other sides get a generous enclosure
ADJ = [('li.5', 'li1', 'licon', 80), ('m1.5', 'met1', 'mcon', 60), ('via.5a', 'met1', 'via', 85),
       ('m2.5', 'met2', 'via', 85), ('via2.5', 'met2', 'via2', 85), ('via3.5', 'met3', 'via3', 90)]
# cut must be covered: (rule, cut, metal)
COV = [('ct.4', 'mcon', 'li1'), ('m1.4', 'mcon', 'met1'), ('m2.4_a', 'via', 'met2'), ('via2.4_a', 'via2', 'met2'),
       ('m3.4_a', 'via2', 'met3'), ('via3.4_a', 'via3', 'met3'), ('m4.3_a', 'via3', 'met4'), ('via4.4_a', 'via4', 'met4'),
       ('m5.3_a', 'via4', 'met5'), ('via.4a_a', 'via', 'met1')]
OFFG = [('li_OFFGRID', 'li1'), ('licon_OFFGRID', 'licon'), ('ct_OFFGRID', 'mcon'), ('m1_OFFGRID', 'met1'),
        ('via_OFFGRID', 'via'), ('m2_OFFGRID', 'met2'), ('via2_OFFGRID', 'via2'), ('m3_OFFGRID', 'met3'),
        ('via3_OFFGRID', 'via3'), ('m4_OFFGRID', 'met4'), ('via4_OFFGRID', 'via4'), ('m5_OFFGRID', 'met5')]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--cases')
    a = ap.parse_args()
    shapes, cases = [], []
    slot = [0]
    PITCH, NCOL = 40000, 12

    def new_slot(rule, kind):
        k = slot[0]; slot[0] += 1
        x0, y0 = (k % NCOL) * PITCH, (k // NCOL) * PITCH
        cases.append(dict(rule=rule, kind=kind, box=[x0 / 1000, y0 / 1000, (x0 + 20000) / 1000, (y0 + 20000) / 1000]))
        return x0 + 2000, y0 + 2000

    def box(layer, x1, y1, x2, y2):
        l, d = LAY[layer]
        shapes.append((l, d, x1, y1, x2, y2))

    def poly(layer, pts):
        l, d = LAY[layer]
        shapes.append((l, d, pts))

    def pad(layer, x, y, w, h):
        """metal around a cut so that the cut-related rules stay quiet"""
        box(layer, x, y, x + w, y + h)

    for m, (w, s, hs, ar, ho) in MET.items():
        rw, rs, rh, ra, rho = MET_RULE[m]
        L = max(10 * w, 2000)
        # width: a wire w-5 / w wide (long enough for the area rule)
        for kind, ww in (('bad', w - 5), ('ok', w)):
            x, y = new_slot(rw, kind); box(m, x, y, x + L, y + ww)
        # space: two wires at s-5 / s, and two squares corner to corner (Euclidean)
        for kind, g in (('bad', s - 5), ('ok', s)):
            x, y = new_slot(rs, kind)
            box(m, x, y, x + L, y + w); box(m, x, y + w + g, x + L, y + 2 * w + g)
        g_ok = 5
        while 2 * g_ok * g_ok < s * s:
            g_ok += 5
        for kind, g in (('bad', g_ok - 5), ('ok', g_ok)):
            # g*sqrt(2) < s for bad, >= s for ok (both on the 5 nm grid)
            x, y = new_slot(rs, kind)
            box(m, x, y, x + 2 * w, y + 2 * w); box(m, x + 2 * w + g, y + 2 * w + g, x + 4 * w + g, y + 4 * w + g)
        # huge-metal space: a 3.2 um block and a wire at hs-5 / hs
        if hs:
            for kind, g in (('bad', hs - 5), ('ok', hs)):
                x, y = new_slot(rh, kind)
                box(m, x, y, x + 3200, y + 3200); box(m, x + 3200 + g, y, x + 3200 + g + w, y + 3200)
        # min area: w x l with l just below / at the area
        for kind in ('bad', 'ok'):
            x, y = new_slot(ra, kind)
            l = int(round(ar * 1e6 / w + 0.5))
            l = -(-l // 5) * 5
            if kind == 'bad':
                l -= 5
            box(m, x, y, x + w, y + l)
        # min hole: a ring with hole area just below / at the limit
        if ho:
            for kind in ('bad', 'ok'):
                x, y = new_slot(rho, kind)
                hw = 350 if m != 'met5' else 350
                hh = -(-int(round(ho * 1e6 / hw)) // 5) * 5
                if kind == 'bad':
                    hh -= 5
                W = max(w, 300)
                box(m, x, y, x + hw + 2 * W, y + W); box(m, x, y + W + hh, x + hw + 2 * W, y + 2 * W + hh)
                box(m, x, y, x + W, y + 2 * W + hh); box(m, x + W + hw, y, x + 2 * W + hw, y + 2 * W + hh)

    for c, (sz, s, lo, hi, rw, rl, rs, rn) in CUT.items():
        E = 400 if c != 'via4' else 600
        def land(x, y, w, h):
            for mm in (lo, hi):
                pad(mm, x - E, y - E, w + 2 * E, h + 2 * E)
        # width (square cut sz-5) and max length (sz x sz+5)
        for kind, d in (('bad', -5), ('ok', 0)):
            x, y = new_slot(rw, kind); box(c, x, y, x + sz + d, y + sz + d); land(x, y, sz, sz)
        for kind, d in (('bad', 5), ('ok', 0)):
            x, y = new_slot(rl, kind); box(c, x, y, x + sz, y + sz + d); land(x, y, sz, sz + d)
        # space
        for kind, g in (('bad', s - 5), ('ok', s)):
            x, y = new_slot(rs, kind); box(c, x, y, x + sz, y + sz); box(c, x + sz + g, y, x + 2 * sz + g, y + sz)
            land(x, y, 2 * sz + g, sz)
        # non-rectangular cut (L of two squares) vs a square
        x, y = new_slot(rn, 'bad')
        poly(c, [(x, y), (x + 2 * sz, y), (x + 2 * sz, y + sz), (x + sz, y + sz), (x + sz, y + 2 * sz), (x, y + 2 * sz)])
        land(x, y, 2 * sz, 2 * sz)
        x, y = new_slot(rn, 'ok'); box(c, x, y, x + sz, y + sz); land(x, y, sz, sz)

    for rule, m, c, e in ENC:
        sz = CUT[c][0]
        other = 400 if c != 'via4' else 600
        lo, hi = CUT[c][2], CUT[c][3]
        for kind, d in (('bad', e - 5), ('ok', e)):
            x, y = new_slot(rule, kind)
            box(c, x, y, x + sz, y + sz)
            box(m, x - d, y - other, x + sz + other, y + sz + other)     # left side at d
            om = hi if m == lo else lo
            if om:
                pad(om, x - other, y - other, sz + 2 * other, sz + 2 * other)

    for rule, m, c, e in ADJ:
        sz = 170 if c in ('licon', 'mcon') else CUT[c][0]
        other = 400
        for kind, d in (('bad', e - 5), ('ok', e)):
            x, y = new_slot(rule, kind)
            box(c, x, y, x + sz, y + sz)
            box(m, x - d, y - d, x + sz + other, y + sz + other)        # left and bottom at d
            if c in CUT:
                om = CUT[c][3] if m == CUT[c][2] else CUT[c][2]
                if om:
                    pad(om, x - other, y - other, sz + 2 * other, sz + 2 * other)
            if c == 'mcon':
                pad('li1', x - other, y - other, sz + 2 * other, sz + 2 * other)

    for rule, c, m in COV:
        sz = CUT[c][0]
        lo, hi = CUT[c][2], CUT[c][3]
        for kind, d in (('bad', 5), ('ok', 0)):
            x, y = new_slot(rule, kind)
            box(c, x, y, x + sz, y + sz)
            box(m, x + d, y - 400, x + sz + 400, y + sz + 400)          # the cut sticks out by d on the left
            om = hi if m == lo else lo
            if om:
                pad(om, x - 400, y - 400, sz + 800, sz + 800)

    for rule, l in OFFG:
        w = MET[l][0] if l in MET else (170 if l == 'licon' else CUT[l][0])
        for kind, d in (('bad', 1), ('ok', 0)):
            x, y = new_slot(rule, kind)
            box(l, x, y, x + max(w, 600) + d, y + max(w, 600))

    write_gds(a.out, 'TOP', shapes)
    if a.cases:
        json.dump(cases, open(a.cases, 'w'), indent=0)
    print('wrote %s: %d shapes, %d cases' % (a.out, len(shapes), len(cases)))


if __name__ == '__main__':
    main()
