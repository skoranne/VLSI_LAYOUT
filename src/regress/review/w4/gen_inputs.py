# File   : gen_inputs.py
# Purpose: KLayout script (klayout -b -r gen_inputs.py -rd out=DIR) writing the OASIS inputs of
#          the W4 review regressions (selfint.ctr, determinism.ctr). Polygons are inserted raw,
#          so self-intersecting and self-overlapping loops reach MAGPARSER unchanged.
#   selfint.oas (dbu 0.001):
#     L1  bow-tie (0,0),(2000,2000),(2000,0),(0,2000)          L2  its two lobes (nonzero rule)
#     L3  bow-tie crossing at a repeated vertex (x + 5000)     L4  its two lobes
#     L5  square traversed twice (winding 2)                   L6  the square
#     L7  pentagram (centre has winding 2)                     L8  box in the pentagram centre
#     L9  figure-eight P, crossing at the lattice point (120,40) (x + 10000)
#     L10 box Q inside P's clockwise lobe                      L11 P's two lobes
#     L12 box over the right half of L1                        L13 L1's right lobe
#   quads.oas: 4000 random slanted quads on L1, 3000 on L2 (fixed seed)
import random

import pya

out = globals().get("out", ".")


def poly(pts, dx=0, dy=0):
    return pya.Polygon([pya.Point(x + dx, y + dy) for x, y in pts], True)


ly = pya.Layout()
ly.dbu = 0.001
top = ly.create_cell("TOP")


def add(layer, *polys):
    li = ly.layer(layer, 0)
    for p in polys:
        top.shapes(li).insert(p)


add(1, poly([(0, 0), (2000, 2000), (2000, 0), (0, 2000)]))
add(2, poly([(0, 0), (1000, 1000), (0, 2000)]), poly([(1000, 1000), (2000, 0), (2000, 2000)]))
add(3, poly([(0, 0), (1000, 1000), (2000, 2000), (2000, 0), (1000, 1000), (0, 2000)], 5000))
add(4, poly([(0, 0), (1000, 1000), (0, 2000)], 5000), poly([(1000, 1000), (2000, 0), (2000, 2000)], 5000))
add(5, poly([(0, 0), (1000, 0), (1000, 1000), (0, 1000), (0, 0), (1000, 0), (1000, 1000), (0, 1000)], 0, 5000))
add(6, poly([(0, 0), (1000, 0), (1000, 1000), (0, 1000)], 0, 5000))
add(7, poly([(0, 0), (2000, 6000), (4000, 0), (-1000, 4000), (5000, 4000)], 0, 10000))
add(8, poly([(1800, 2300), (2200, 2300), (2200, 2700), (1800, 2700)], 0, 10000))
add(9, poly([(0, 0), (180, 60), (180, 0), (0, 120)], 10000))
add(10, poly([(150, 22), (170, 22), (170, 40), (150, 40)], 10000))
add(11, poly([(0, 0), (120, 40), (0, 120)], 10000), poly([(120, 40), (180, 0), (180, 60)], 10000))
add(12, poly([(1000, 0), (3000, 0), (3000, 2000), (1000, 2000)]))
add(13, poly([(1000, 1000), (2000, 0), (2000, 2000)]))
ly.write(out + "/selfint.oas")

ly2 = pya.Layout()
ly2.dbu = 0.001
top2 = ly2.create_cell("TOP")
rnd = random.Random(12345)
for layer, n in ((1, 4000), (2, 3000)):
    li = ly2.layer(layer, 0)
    for _ in range(n):
        x, y = rnd.randrange(0, 40000), rnd.randrange(0, 40000)
        top2.shapes(li).insert(poly([(x, y), (x + 37, y + 5), (x + 50, y + 60), (x + 3, y + 41)]))
ly2.write(out + "/quads.oas")
