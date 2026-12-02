#!/usr/bin/env python3
"""gen_cases.py OUTDIR : small reproducing cases for any-angle OVERUNDER / UNDEROVER with an exact
rational golden (cgal_morph_gold).

The chamfered offset (KLayout mode 2) needs the unit direction of every boundary edge. It is
rational when the edge length is rational, so every case is built to keep *all* edges of the
input and of the exact intermediates rational:
  * straight bars in the Pythagorean directions (4,3)/5 and (-3,4)/5; offsets and miters of those
    stay on lines of the same directions, and their crossings are rational points;
  * curvilinear lenses whose vertices lie on an integer circle at angles 2*alpha, where alpha has a
    rational unit vector (tan(alpha/2) rational). The chord between angles 2a and 2b points along
    a + b + 90 deg, again a rational unit vector (a product of two). Sharp tips are chamfered
    (turn > 90 deg); the chamfer is perpendicular to the tip bisector, which is the lens axis by
    symmetry, so it is rational too. Lenses can be rotated by the rational rotation (4,3)/5.
Writes OUTDIR/shapes.json (for the OASIS writer) and OUTDIR/<case>.json per (shape, d).
env SCALE=k multiplies every coordinate and distance by k (a k-times finer grid for the same geometry).
"""
import json, os, sys
from fractions import Fraction as Fr

out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def bar(p0, L, W):
    """rectangle from p0, length L along (4,3)/5, width W along (-3,4)/5 (L, W multiples of 5)."""
    tx, ty = 4 * L // 5, 3 * L // 5
    nx, ny = -3 * W // 5, 4 * W // 5
    x, y = p0
    return [[x, y], [x + tx, y + ty], [x + tx + nx, y + ty + ny], [x + nx, y + ny]]


def sq_unit(t):
    """unit vector of angle 2*alpha where tan(alpha/2) = t: (u)^2 with u = ((1-t^2), 2t)/(1+t^2)."""
    t = Fr(t)
    ux, uy = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    return ux * ux - uy * uy, 2 * ux * uy


def lens(R, ts):
    """symmetric lens about the x axis: upper arc on the circle |P - (0,-c)| = R through the points at
    angles 2*alpha (and 180 - 2*alpha), lower arc mirrored. The first t gives the tips."""
    ang = []
    for t in ts:
        cx, cy = sq_unit(t)
        ang.append((cx, cy)); ang.append((-cx, cy))
    ang.sort(key=lambda v: -v[0])                 # from the right tip, counter-clockwise
    c = R * ang[0][1]
    pts = []
    for cx, cy in ang:
        x, y = R * cx, R * cy - c
        assert x.denominator == 1 and y.denominator == 1, "R must clear the denominators"
        pts.append((int(x), int(y)))
    assert pts[0][1] == 0 and pts[-1][1] == 0
    low = [(x, -y) for (x, y) in reversed(pts[1:-1])]
    return [list(p) for p in pts + low]


def rot43(ring):
    out = []
    for x, y in ring:
        assert (4 * x - 3 * y) % 5 == 0 and (3 * x + 4 * y) % 5 == 0
        out.append([(4 * x - 3 * y) // 5, (3 * x + 4 * y) // 5])
    return out


shapes, cases = {}, []
# 1. two parallel bars 400 dbu wide; perpendicular gap (-3 sx + 4 sy)/5 - 400
#    open : shift (1, 751)  -> gap 200.2 dbu > 2d: the exact closing keeps the gap
#    close: shift (-1, 749) -> gap 199.8 dbu < 2d: the exact closing bridges it
b1 = bar((0, 0), 2000, 400)
shapes["gap_open"] = [b1, bar((1, 751), 2000, 400)]
shapes["gap_close"] = [b1, bar((-1, 749), 2000, 400)]
# 2. a slot (U shape) of width 200.2 / 199.8: the two bars joined by a base bar
base = bar((-160, -120), 800, 1040)
shapes["slot_open"] = [b1, bar((1, 751), 2000, 400), base]
shapes["slot_close"] = [b1, bar((-1, 749), 2000, 400), base]
# 3. curvilinear lens, 6 vertices per arc, chamfered tips (polygon tip angle 78.6 deg),
#    R = lcm(169, 25, 289): circle points at 45.2, 56.1, 73.7 deg and mirrored
shapes["lens"] = [lens(1221025, ["1/5", "1/4", "1/3"])]
# 4. rosette: three lenses at 0 deg, rotated by atan(3/4) and by 90 deg; concave corners where they cross
L0 = lens(21125, ["1/5", "1/3"])
shapes["rosette"] = [L0, rot43(L0), [[-y, x] for x, y in L0]]

D = {"gap_open": [100], "gap_close": [100], "slot_open": [100], "slot_close": [100],
     "lens": [1000, 20000], "rosette": [500, 2000]}
K = int(os.environ.get("SCALE", "1"))
shapes = {n: [[[K * x, K * y] for x, y in r] for r in rings] for n, rings in shapes.items()}
D = {n: [K * d for d in v] for n, v in D.items()}
for name, rings in shapes.items():
    for d in D[name]:
        c = "%s_d%d" % (name, d // K)
        json.dump({"A": rings, "d": [d, 1], "shape": name}, open(os.path.join(out, c + ".json"), "w"))
        cases.append(c)
json.dump(shapes, open(os.path.join(out, "shapes.json"), "w"))
print(" ".join(cases))
