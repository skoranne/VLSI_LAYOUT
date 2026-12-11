#!/usr/bin/env python3
"""Random sky130 BEOL layout for the MAGPARSER-vs-KLayout DRC cross-check.

  gen_drc_fuzz.py out.gds [--seed N] [--n 400] [--size 40] [--offgrid 0.02] [--polys 0.0] [--dups 0.0]

Boxes on li1/licon/mcon/met1..met5/via..via4 with widths, gaps and enclosures drawn around the
rule thresholds (half of them on exact boundary values), wide (>= 3 um) metal blocks, cuts on
and off their landing metals, Manhattan polygons as overlapping boxes, and a few off-grid
vertices; --polys draws that fraction of the L/T shapes as single polygons (raw non-box shapes),
--dups duplicates that fraction of the cuts (identical shapes, as in DEF-derived layouts). Coordinates in dbu (0.001 um), on the 5 nm grid except the off-grid fraction."""
import argparse, random, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gdsw import write_gds

LAY = dict(li1=(67, 20), licon=(66, 44), mcon=(67, 44), met1=(68, 20), via=(68, 44), met2=(69, 20),
           via2=(69, 44), met3=(70, 20), via3=(70, 44), met4=(71, 20), via4=(71, 44), met5=(72, 20))
# min width, min space, cut size, cut enclosures (lower metal, upper metal) for the cut above
METAL = dict(li1=(170, 170), met1=(140, 140), met2=(140, 140), met3=(300, 300), met4=(300, 300), met5=(1600, 1600))
CUT = dict(licon=(170, None, 'li1'), mcon=(170, 'li1', 'met1'), via=(150, 'met1', 'met2'), via2=(200, 'met2', 'met3'),
           via3=(200, 'met3', 'met4'), via4=(800, 'met4', 'met5'))


def g5(v):
    return int(round(v / 5.0)) * 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--n', type=int, default=400)
    ap.add_argument('--size', type=float, default=40.0)
    ap.add_argument('--offgrid', type=float, default=0.02)
    ap.add_argument('--polys', type=float, default=0.0)
    ap.add_argument('--dups', type=float, default=0.0)
    a = ap.parse_args()
    R = random.Random(a.seed)
    S = int(a.size * 1000)
    shapes = []

    def put(layer, x1, y1, x2, y2, og=True):
        if og and R.random() < a.offgrid:
            x2 += R.choice([1, 2, 3, 4])
        if x2 > x1 and y2 > y1:
            l, d = LAY[layer]
            shapes.append((l, d, x1, y1, x2, y2))

    def near(v):
        """a value around threshold v: exactly v, v - 5, v + 5, or a spread"""
        r = R.random()
        if r < 0.3: return v
        if r < 0.5: return v - 5
        if r < 0.6: return v + 5
        return g5(v * R.uniform(0.4, 2.5))

    for _ in range(a.n):
        k = R.random()
        if k < 0.55:
            # metal wire (sometimes with a neighbour at a near-threshold gap, or an L / notch)
            m = R.choice(list(METAL))
            w, s = METAL[m]
            x, y = g5(R.uniform(0, S)), g5(R.uniform(0, S))
            ww = near(w)
            ln = g5(R.uniform(w, 12 * w))
            if R.random() < 0.5:
                put(m, x, y, x + ln, y + ww)
                if R.random() < 0.5:
                    gap = near(s)
                    off = g5(R.uniform(-ln, ln))
                    put(m, x + off, y + ww + gap, x + off + g5(R.uniform(w, 8 * w)), y + ww + gap + near(w))
                if R.random() < 0.3 and R.random() < a.polys:   # L as one polygon
                    lw, lh = near(w), g5(R.uniform(w, 6 * w))
                    xa = x + g5(R.uniform(0, ln - lw)) if ln > lw else x
                    l_, d_ = LAY[m]
                    shapes.append((l_, d_, [(x, y), (x + ln, y), (x + ln, y + ww), (xa + lw, y + ww), (xa + lw, y + ww + lh),
                                            (xa, y + ww + lh), (xa, y + ww), (x, y + ww)]))
                elif R.random() < 0.3:   # L or T
                    put(m, x + g5(R.uniform(0, ln)), y, x + g5(R.uniform(0, ln)) + near(w), y + g5(R.uniform(w, 6 * w)))
            else:
                put(m, x, y, x + ww, y + ln)
                if R.random() < 0.5:
                    gap = near(s)
                    off = g5(R.uniform(-ln, ln))
                    put(m, x + ww + gap, y + off, x + ww + gap + near(w), y + off + g5(R.uniform(w, 8 * w)))
            if R.random() < 0.15:     # corner-to-corner neighbour
                dx, dy = near(s // 2 + 20), near(s // 2 + 20)
                put(m, x - dx - w, y - dy - w, x - dx, y - dy)
        elif k < 0.62:
            # wide metal block (huge metal) with a thin neighbour
            m = R.choice(['met1', 'met2', 'met3', 'met4'])
            w, s = METAL[m]
            x, y = g5(R.uniform(0, S)), g5(R.uniform(0, S))
            bw, bh = g5(R.uniform(2500, 4500)), g5(R.uniform(2500, 4500))
            put(m, x, y, x + bw, y + bh)
            if R.random() < 0.5:
                put(m, x + bw - 2 * w, y + bh, x + bw - w, y + bh + g5(R.uniform(200, 900)))   # stub
            gap = near(2 * s if m in ('met1', 'met2') else 400)
            put(m, x + bw + gap, y + g5(R.uniform(-500, bh)), x + bw + gap + near(w), y + g5(R.uniform(0, bh + 500)))
        elif k < 0.95:
            # cut with landing metals, enclosure near the thresholds
            c = R.choice(list(CUT))
            cs, lo, hi = CUT[c]
            x, y = g5(R.uniform(0, S)), g5(R.uniform(0, S))
            sz = cs if R.random() < 0.85 else near(cs)
            sz2 = sz if R.random() < 0.9 else g5(sz * 2)
            put(c, x, y, x + sz, y + sz2)
            if R.random() < a.dups:
                put(c, x, y, x + sz, y + sz2, og=False)
            for m in (lo, hi):
                if m is None or R.random() < 0.05:
                    continue
                e = [R.choice([0, 25, 30, 40, 45, 55, 60, 65, 80, 85, 90, 120, 190, 310, 5]) for _ in range(4)]
                if m == 'met5':
                    e = [R.choice([300, 310, 320, 400]) for _ in range(4)]
                if m == 'met4' and c == 'via4':
                    e = [R.choice([180, 190, 200, 250]) for _ in range(4)]
                put(m, x - e[0], y - e[1], x + sz + e[2], y + sz2 + e[3])
            if R.random() < 0.25:   # a second cut nearby
                gap = near({170: 190, 150: 170, 200: 200, 800: 800}.get(cs, 200))
                put(c, x + sz + gap, y, x + 2 * sz + gap, y + sz2)
        else:
            # small patches (min area) and holes (ring)
            m = R.choice(list(METAL))
            w, s = METAL[m]
            x, y = g5(R.uniform(0, S)), g5(R.uniform(0, S))
            if R.random() < 0.5:
                put(m, x, y, x + near(w), y + near(w * 2))
            else:
                hw_, hh = g5(R.uniform(100, 600)), g5(R.uniform(100, 600))
                put(m, x, y, x + hw_ + 2 * w, y + w)
                put(m, x, y + w + hh, x + hw_ + 2 * w, y + 2 * w + hh)
                put(m, x, y, x + w, y + 2 * w + hh)
                put(m, x + w + hw_, y, x + 2 * w + hw_, y + 2 * w + hh)
    write_gds(a.out, 'TOP', shapes)
    print('wrote %s: %d shapes (seed %d)' % (a.out, len(shapes), a.seed))


if __name__ == '__main__':
    main()
