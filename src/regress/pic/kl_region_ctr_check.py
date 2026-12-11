# KLayout ground truth for ctr/region_pic.ctr: every mapped REGION output in
# region_pic_out.oas against the same operation in KLayout on pic_test.oas (dbu 1 nm), and the
# violation counts of the PIC checks (from the MAGPARSER log) against KLayout edge-pair checks.
#
#   klayout -b -r kl_region_ctr_check.py -rd dir=<src/regress/pic/ctr>
#
# Pass criteria per layer: XOR residue thinner than 2 dbu (XOR.sized(-1) empty; snap-rounding
# differences only), strict XOR 0 where both sides are exact (merge, cell extraction, shrink);
# the closing chain is checked step-wise (it is ill-conditioned at near-tangent concave
# junctions: see kl_region_check.py). Prints CTRCHECK lines and "CTRCHECK RESULT PASS|FAIL".
import math
import re
import pya

fails = 0
ly = pya.Layout(); ly.read(dir + "/pic_test.oas")
top = ly.top_cell()
def flat(cell, l, d):
    return pya.Region(cell.begin_shapes_rec(ly.layer(l, d))).merged()
A, B = flat(top, 1, 0), flat(top, 2, 0)
ring_cell = ly.cell("RING"); mzi_cell = ly.cell("MZI")
out = pya.Layout(); out.read(dir + "/region_pic_out.oas")
otop = out.top_cell()
def ours(l):
    li = out.find_layer(l, 0)
    return pya.Region() if li is None else pya.Region(otop.begin_shapes_rec(li)).merged()

def ringp(cx, cy, r0, r1, n):
    o = [pya.Point(int(round(cx + r1 * math.cos(2 * math.pi * k / n))), int(round(cy + r1 * math.sin(2 * math.pi * k / n)))) for k in range(n)]
    p = pya.Polygon(o)
    if r0 > 0:
        p.insert_hole([pya.Point(int(round(cx + r0 * math.cos(2 * math.pi * k / n))), int(round(cy + r0 * math.sin(2 * math.pi * k / n)))) for k in range(n)])
    return p

def circ(d, n):
    return pya.Polygon([pya.Point(int(round(d * math.cos(2 * math.pi * k / n))), int(round(d * math.sin(2 * math.pi * k / n)))) for k in range(n)])

def check(name, l, kl, strict=False, thin_k=1, rel=None):
    global fails
    o = ours(l)
    x = o ^ kl
    xa = x.area()
    thin = x.sized(-thin_k).is_empty()
    if rel is not None:
        ok = xa <= rel * max(1, kl.area())
    else:
        ok = thin and (xa == 0 if strict else True)
    fails += not ok
    print("CTRCHECK %-8s layer %d area ours=%d kl=%d xor_area=%d thin=%s polys ours=%d kl=%d %s" % (
        name, l, o.area(), kl.area(), xa, thin, o.count(), kl.count(), "ok" if ok else "FAIL"))

check("u", 110, A | B)
check("i", 111, A & B)
check("n", 112, A - B)
check("x", 113, A ^ B)
check("g3", 114, A | B)
check("clad", 120, A.sized(2000, 2000, 2))
check("clad0", 121, A.sized(1000, 1000, 0))
check("cladr", 122, A.minkowski_sum(circ(1500, 128)).merged(), thin_k=2)
check("sh", 123, A.sized(-200, -200, 2))
check("trench", 124, A.sized(3000) - A.sized(1000))
check("closeg", 129, A.sized(300, 300, 2))
check("close", 125, ours(129).sized(-300, -300, 2))     # step 2 on the same input (step-wise)
check("hc", 126, B & A.sized(2000))
check("win", 127, A & pya.Region(pya.Box(-15000, -15000, 15000, 15000)))
check("m", 128, A, strict=True)
check("rc", 130, flat(ring_cell, 1, 0), strict=True)
check("mc", 131, flat(mzi_cell, 1, 0), strict=True)
check("lit", 132, pya.Region(ringp(0, 0, 9750, 10250, 720)))
check("litc", 133, pya.Region(ringp(50000, 50000, 0, 5000, 256)))

# PIC checks: violation counts from the MAGPARSER log vs KLayout edge pairs
log = open(dir + "/region_pic.log").read()
got = {}
for m in re.finditer(r"PICCHECK (\w+) (\S+)(?: (region:\S+))? limit_dbu=([\d.]+) violations=(\d+)", log):
    got[(m.group(1), m.group(2), float(m.group(4)))] = int(m.group(5))
R = flat(ring_cell, 1, 0)
E = pya.Region.Euclidian
exp = {("widthcheck", "region:rc", 499.0): R.width_check(499, False, E).count(),
       ("widthcheck", "region:rc", 500.0): R.width_check(500, False, E).count(),
       ("widthcheck", "region:wg", 400.0): A.width_check(400, False, E).count(),
       ("spacecheck", "region:rc", 200.0): R.space_check(200, False, E).count(),
       ("spacecheck", "region:rc", 201.0): R.space_check(201, False, E).count(),
       ("sepcheck", "region:wg", 500.0): A.separation_check(B, 500, False, E).count()}
for k, v in exp.items():
    g = got.get(k, -1)
    # same emptiness; counts within 2 % (edge fragmentation of the merged outlines differs)
    ok = g >= 0 and (g == 0) == (v == 0) and abs(g - v) <= max(2, 0.02 * v)
    fails += not ok
    print("CTRCHECK %-10s %-10s limit=%5.0f ours=%d kl=%d %s" % (k[0], k[1], k[2], g, v, "ok" if ok else "FAIL"))
# cross-section of the ring cell at x = 0 against KLayout Edges inside the region
cut = pya.Edges([pya.Edge(0, -12000, 0, 12000)]) & R
kl_iv = sorted((min(e.p1.y, e.p2.y) + 12000, max(e.p1.y, e.p2.y) + 12000) for e in cut.merged().each())
csv = [tuple(float(v) * 1000 for v in l.split(",")[:2]) for l in open(dir + "/xsect_ring.csv").read().split("\n")[1:] if l]
ok = len(csv) == len(kl_iv) and all(abs(a[0] - b[0]) <= 1 and abs(a[1] - b[1]) <= 1 for a, b in zip(csv, kl_iv))
fails += not ok
print("CTRCHECK xsect ring x=0 ours=%s kl=%s %s" % (csv, kl_iv, "ok" if ok else "FAIL"))
print("CTRCHECK RESULT %s" % ("PASS" if fails == 0 else "FAIL"))
