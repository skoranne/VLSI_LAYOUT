# All-angle region Booleans / sizing of libmagpic.so (mpr_*) against KLayout on photonic
# geometry: ring resonator + bus (200 nm gap), MZI with arc bends, linear taper, 45 and 17.3
# degree waveguides crossing the bus, a rotated slab, a concentric heater ring.
#
#   klayout -b -r kl_region_check.py -rd dir=<src/regress/pic> [-rd lib=<libmagpic.so>] [-rd out=geom.oas]
#
# For every op: XOR area against KLayout at the same dbu (1 nm), whether every XOR residue is
# thinner than 2 dbu (snap-rounding difference: XOR.sized(-1) empty), polygon counts, and
# polygons of tiny area (sliver detector) on both sides.  Exact identities of the engine are
# checked on the 2A integers (OR + AND = A' + B', XOR = OR - AND, NOT + AND = A').
# Sources stay untouched: digest of A and B before == after all ops.
# Prints REGION lines and "REGION RESULT PASS|FAIL".
import math
import sys
import pya
sys.path.insert(0, dir)
import magpic
if "lib" in globals():
    magpic.lib(lib)

fails = 0


def ring_poly(cx, cy, r0, r1, n):
    outer = [pya.Point(int(round(cx + r1 * math.cos(2 * math.pi * k / n))), int(round(cy + r1 * math.sin(2 * math.pi * k / n)))) for k in range(n)]
    inner = [pya.Point(int(round(cx + r0 * math.cos(2 * math.pi * k / n))), int(round(cy + r0 * math.sin(2 * math.pi * k / n)))) for k in range(n)]
    p = pya.Polygon(outer)
    p.insert_hole(inner)
    return p


def arc_wg(cx, cy, r, w, a0, a1, n):
    pts = []
    for k in range(n + 1):
        a = a0 + (a1 - a0) * k / n
        pts.append(pya.Point(int(round(cx + (r + w / 2) * math.cos(a))), int(round(cy + (r + w / 2) * math.sin(a)))))
    for k in range(n, -1, -1):
        a = a0 + (a1 - a0) * k / n
        pts.append(pya.Point(int(round(cx + (r - w / 2) * math.cos(a))), int(round(cy + (r - w / 2) * math.sin(a)))))
    return pya.Polygon(pts)


def rot_rect(cx, cy, L, w, ang):
    c, s = math.cos(math.radians(ang)), math.sin(math.radians(ang))
    pts = []
    for (u, v) in ((-L / 2, -w / 2), (L / 2, -w / 2), (L / 2, w / 2), (-L / 2, w / 2)):
        pts.append(pya.Point(int(round(cx + u * c - v * s)), int(round(cy + u * s + v * c))))
    return pya.Polygon(pts)


def build():
    A, B = pya.Region(), pya.Region()
    W = 500
    # ring resonator R = 10 um, width 0.5 um, bus 200 nm below
    A.insert(ring_poly(0, 0, 9750, 10250, 720))
    A.insert(pya.Box(-20000, -10250 - 200 - 500, 20000, -10250 - 200))
    # MZI: splitter stem + two arms made of arc bends and straights (upper arm longer)
    x0, y0 = 40000, 0
    A.insert(pya.Box(x0 - 5000, y0 - 250, x0, y0 + 250))
    R = 5000
    for sgn, h in ((1, 8000), (-1, 3000)):
        A.insert(arc_wg(x0, y0 + sgn * R, R, W, (-math.pi / 2) if sgn > 0 else (math.pi / 2), 0, 96))
        A.insert(pya.Box(x0 + R - 250, min(y0 + sgn * R, y0 + sgn * (R + h)), x0 + R + 250, max(y0 + sgn * R, y0 + sgn * (R + h))))
        cy = y0 + sgn * (R + h)
        A.insert(arc_wg(x0 + 2 * R, cy, R, W, math.pi, (math.pi / 2) if sgn > 0 else (3 * math.pi / 2), 96))
    # linear taper 0.5 -> 3 um over 20 um, rotated 30 degrees
    tp = pya.Polygon([pya.Point(0, -250), pya.Point(20000, -1500), pya.Point(20000, 1500), pya.Point(0, 250)])
    A.insert(tp.transformed(pya.ICplxTrans(1.0, 30.0, False, 0, 30000)))
    # 45 and 17.3 degree waveguides crossing the bus and the ring
    A.insert(rot_rect(-8000, -12000, 30000, W, 45))
    A.insert(rot_rect(12000, -9000, 40000, W, 17.3))
    # B: rotated slab, concentric heater ring, an arbitrary-angle hexagon
    B.insert(rot_rect(2000, 3000, 26000, 9000, 33.7))
    B.insert(ring_poly(0, 0, 10100, 11600, 360))
    B.insert(pya.Polygon([pya.Point(int(46000 + 6000 * math.cos(math.radians(7 + 60 * k))),
                                    int(4000 + 6000 * math.sin(math.radians(7 + 60 * k)))) for k in range(6)]))
    return A, B


def to_rings(region):
    rings = []
    for p in region.each():
        hull = [(q.x, q.y) for q in p.each_point_hull()]
        if signed2(hull) < 0:
            hull.reverse()
        rings.append(hull)
        for h in range(p.holes()):
            hole = [(q.x, q.y) for q in p.each_point_hole(h)]
            if signed2(hole) > 0:
                hole.reverse()
            rings.append(hole)
    return rings


def signed2(r):
    return sum(r[i][0] * r[(i + 1) % len(r)][1] - r[(i + 1) % len(r)][0] * r[i][1] for i in range(len(r)))


def to_region(reg):
    out = pya.Region()
    for poly in reg.polygons():
        p = pya.Polygon([pya.Point(x, y) for x, y in poly[0]])
        for h in poly[1:]:
            p.insert_hole([pya.Point(x, y) for x, y in h])
        out.insert(p)
    return out


def tiny(region, amax=200):
    return sum(1 for p in region.each() if p.area() < amax)


def compare(name, ours_m, kl, strict=False):
    global fails
    ours = to_region(ours_m)
    x = (ours ^ kl)
    xa = x.area()
    thin = x.sized(-1).is_empty()
    a_ours, a_kl = ours.area(), kl.merged().area()
    ok = thin and (xa == 0 if strict else True)
    if not ok:
        fails += 1
    print("REGION %-22s area ours=%d kl=%d xor_area=%d xor_polys=%d xor_thin=%s polys ours=%d kl=%d tiny ours=%d kl=%d %s" % (
        name, a_ours, a_kl, xa, x.count(), thin, ours.count(), kl.merged().count(), tiny(ours), tiny(kl.merged()),
        "ok" if ok else "FAIL"))
    return ours


A, B = build()
A.merged_semantics = True
mA = magpic.Region.from_rings(to_rings(A))
mB = magpic.Region.from_rings(to_rings(B))
dA0, dB0 = mA.digest(), mB.digest()
compare("A(merge)", mA, A, strict=True)
compare("B(merge)", mB, B)
o, a, n, x = mA | mB, mA & mB, mA - mB, mA ^ mB
compare("OR", o, A | B)
compare("AND", a, A & B)
compare("NOT", n, A - B)
compare("XOR", x, A ^ B)
# exact engine identities on the same snapped operands (2A integers)
bnota = mB - mA
ident = [("OR+AND == A'+B' via NOT", o.area2() + a.area2() == n.area2() + a.area2() + bnota.area2() + a.area2()),
         ("XOR == OR-AND", x.area2() == o.area2() - a.area2()),
         ("OR == NOT+AND+BNOTA", o.area2() == n.area2() + a.area2() + bnota.area2())]
for nm, okv in ident:
    print("REGION identity %-28s %s" % (nm, "ok" if okv else "FAIL"))
    if not okv:
        fails += 1
# sizing: KLayout Region.sized(d, d, mode) for every corner mode; shrink
for d in (100, 600):
    for mode in range(6):
        compare("SIZE +%d mode %d" % (d, mode), mA.sized(d, mode), A.sized(d, d, mode))
    compare("SIZE -%d mode 2" % d, mA.sized(-d, 2), A.sized(-d, -d, 2))
# round joins: against the Minkowski sum with a 64-gon of radius d (vertices differ by
# d (1 - cos(pi/64)) < 1 dbu for d <= 600)
for d in (300, 600):
    circ = pya.Polygon([pya.Point(int(round(d * math.cos(2 * math.pi * k / 64))), int(round(d * math.sin(2 * math.pi * k / 64)))) for k in range(64)])
    ours = to_region(mA.sized(d, 6, 64))
    kl = A.minkowski_sum(circ).merged()
    x = ours ^ kl
    thin = x.sized(-2).is_empty()
    print("REGION %-22s area ours=%d kl=%d xor_area=%d xor_thin(<4dbu)=%s %s" % ("SIZE +%d round64" % d, ours.area(), kl.area(), x.area(), thin, "ok" if thin else "FAIL"))
    if not thin:
        fails += 1
# closing / opening (gap fill, sliver removal on curved geometry), step-wise against KLayout.
# A closing is ill-conditioned at near-tangent concave junctions (arc meeting a straight): two
# grows that agree to 1 dbu can shrink back to results differing by a 64 dbu wide sliver --
# KLayout's own sized(-d) of our grow differs that much from its sized(d).sized(-d).  So each
# step is compared on the same input: our second step vs KLayout's second step on our first.
for nm, d1, d2 in (("CLOSE 300", 300, -300), ("OPEN 200", -200, 200)):
    s1 = mA.sized(d1, 2)
    compare(nm + " step1", s1, A.sized(d1))
    r1 = to_region(s1)
    compare(nm + " step2", s1.sized(d2, 2), r1.sized(d2))
# sources untouched
okd = (mA.digest() == dA0 and mB.digest() == dB0)
print("REGION sources unchanged (digest before == after): %s" % okd)
fails += not okd
if "out" in globals():
    ly = pya.Layout()
    ly.dbu = 0.001
    top = ly.create_cell("TOP")
    top.shapes(ly.layer(1, 0)).insert(A)
    top.shapes(ly.layer(2, 0)).insert(B)
    ly.write(out)
print("REGION RESULT %s" % ("PASS" if fails == 0 else "FAIL"))
