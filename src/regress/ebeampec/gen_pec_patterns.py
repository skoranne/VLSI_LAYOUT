#!/usr/bin/env python3
"""Proximity-effect test patterns for the ebeampec regression (gdstk; 1 dbu = 1 nm).

  gen_pec_patterns.py OUT.oas [--chip N]

All sizes in um; beta = 30 um, so "large" means >> 6 beta = 180 um. Each case is its own layer
and lies in its own region of the die (regions are >= 2 mm apart, far beyond the PSF range).

  10/0  isolated line, 0.1 x 400                       (closed form: erf, single box)
  11/0  large pad 600 x 600 (the half-plane case)       (closed form: edge energy 1/2, dose 1)
  12/0  dense grating, 0.1 lines on 0.4 pitch, 3000 lines x 400 long (1200 x 400 um)
        (closed form at the centre: D = (1 + eta) / (1 + 2 eta w / p))
  13/0  200 x 200 pad with a 0.1 line 1 um from its edge, plus the same line 1 mm away
        (the classic pad / fine-line proximity case; small enough for exact=1)
  14/0  L-shaped 300 um pad drawn as one polygon (MAGPARSER heals it into abutting boxes) with a
        0.2 line in its notch: shared box edges must not become control points
  15/0  (--chip N) synthetic 3 x 3 mm "chip": N random lines (0.05-0.5 wide, 2-60 long) and
        N/50 random pads (5-80 um), for timing (CPU host vs GPU) and CPU/GPU agreement
"""
import argparse
import gdstk
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('out')
ap.add_argument("--chip", type=int, default=60000)
a = ap.parse_args()

lib = gdstk.Library(unit=1e-6, precision=1e-9)
top = lib.new_cell('PECTEST')


def rect(x1, y1, x2, y2, layer):
    top.add(gdstk.rectangle((x1, y1), (x2, y2), layer=layer, datatype=0))


# 10: isolated line at (0, 0)
rect(0.0, -200.0, 0.1, 200.0, 10)
# 11: large pad at (3000, 0)
rect(3000.0, -300.0, 3600.0, 300.0, 11)
# 12: grating at (6000, 0): line k from x = 6000 - 600 + 0.4 k, k = 0 .. 2999
for k in range(3000):
    x = 5400.0 + 0.4 * k
    rect(x, -200.0, x + 0.1, 200.0, 12)
# 13: pad + line at (0, 3000), far line at (1000, 3000)
rect(-200.0, 2900.0, 0.0, 3100.0, 13)
rect(1.0, 2900.0, 1.1, 3100.0, 13)
rect(1000.0, 2900.0, 1000.1, 3100.0, 13)
# 14: L-shaped pad (one polygon) + a line in the notch, at (3000, 3000)
top.add(gdstk.Polygon([(3000, 3000), (3300, 3000), (3300, 3150), (3150, 3150), (3150, 3300), (3000, 3300)],
                      layer=14, datatype=0))
rect(3200.0, 3200.0, 3200.2, 3300.0, 14)
# 15: synthetic chip at (5000, 2000), 3 x 3 mm, disjoint shapes on a 2 um cell grid
if a.chip > 0:
    rng = np.random.default_rng(15)
    occ = set()
    x0, y0, cell = 5000.0, 2000.0, 2.0
    span = 3000.0
    n = 0
    tries = 0
    while n < a.chip and tries < 20 * a.chip:
        tries += 1
        if n % 50 == 49:
            w = h = float(rng.uniform(5, 80))
        else:
            w = float(rng.choice([0.05, 0.1, 0.2, 0.5])); h = float(rng.uniform(2, 60))
            if rng.random() < 0.5:
                w, h = h, w
        x = x0 + cell * rng.integers(0, int((span - w) / cell))
        y = y0 + cell * rng.integers(0, int((span - h) / cell))
        c1 = (int((x - x0) // cell), int((y - y0) // cell))
        c2 = (int((x + w - x0) // cell) + 2, int((y + h - y0) // cell) + 2)    # >= 1 free cell gap
        cells = [(i, j) for i in range(c1[0], c2[0]) for j in range(c1[1], c2[1])]
        if any(c in occ for c in cells):
            continue
        occ.update(cells)
        rect(x, y, x + w, y + h, 15)
        n += 1
    print('chip shapes', n)
lib.write_oas(a.out)
print('wrote', a.out)
