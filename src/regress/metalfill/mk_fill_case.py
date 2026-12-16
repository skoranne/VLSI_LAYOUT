# Synthetic SKY130-like routed block for the metal-fill regression (KLayout Python):
#   klayout -b -r mk_fill_case.py -rd out=case.gds [-rd seed=1] [-rd size=160]
# prBoundary 235/4; met1 power rails (labelled VPWR / VGND on 68/5) every 2.72 um; random
# min-width wire segments on the LEF tracks of met1 (H), met2 (V), met3 (H), met4 (V); a 5 um met4
# strap (huge metal) and two 1.6 um met5 straps; via / via2 stacks with legal landing pads that
# connect some wires (multi-layer nets); L-shaped met3 polygons (rectilinear, not boxes); a glass
# opening (76/20) that blocks fill.  Written as GDSII, so db_metalfill also reads labels and
# polygons through the layout model.
import pya, random

seed = int(globals().get("seed", 1))
size = float(globals().get("size", 160.0))
random.seed(seed)
ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell("FILLCASE")
U = lambda v: int(round(v * 1000))
L = lambda l, d: ly.layer(l, d)
def box(l, d, x1, y1, x2, y2):
    top.shapes(L(l, d)).insert(pya.Box(U(x1), U(y1), U(x2), U(y2)))

S = size
box(235, 4, 0, 0, S, S)
# met1 rails (0.48 wide) every 2.72 um, alternating VPWR / VGND
y = 0.0; k = 0
while y + 0.48 < S:
    box(68, 20, 0.5, y, S - 0.5, y + 0.48)
    top.shapes(L(68, 5)).insert(pya.Text("VPWR" if k % 2 == 0 else "VGND", U(1.0), U(y + 0.24)))
    y += 2.72; k += 1

def wires(gds, horiz, pitch, off, w, density, lmin, lmax, avoid_rails=False):
    segs = []
    n = int((S - 2) / pitch)
    for i in range(n):
        c = off + i * pitch
        if c < 1.0 or c > S - 1.0:
            continue
        if avoid_rails and horiz:
            ph = c % 2.72
            if ph < 0.48 + 0.14 + w / 2 + 0.05 or ph > 2.72 - 0.14 - w / 2 - 0.05:
                continue
        if random.random() > density:
            continue
        p = 1.0 + random.random() * 20
        while p < S - 1.0:
            ln = lmin + random.random() * (lmax - lmin)
            e = min(p + ln, S - 1.0)
            # snap to 5 nm
            a, b = round(p * 200) / 200, round(e * 200) / 200
            lo, hi = round((c - w / 2) * 200) / 200, round((c + w / 2) * 200) / 200
            if horiz:
                box(gds, 20, a, lo, b, hi); segs.append((a, lo, b, hi))
            else:
                box(gds, 20, lo, a, hi, b); segs.append((lo, a, hi, b))
            p = e + 2 + random.random() * 25
    return segs

m1 = wires(68, True, 0.34, 0.17, 0.14, 0.25, 2, 15, avoid_rails=True)
m2 = wires(69, False, 0.46, 0.23, 0.14, 0.20, 3, 30)
m3 = wires(70, True, 0.68, 0.34, 0.30, 0.25, 5, 40)
m4 = wires(71, False, 0.92, 0.46, 0.30, 0.20, 5, 40)
# huge met4 strap and met5 straps
box(71, 20, S * 0.5, 2, S * 0.5 + 5.0, S - 2)
box(72, 20, 2, S * 0.3, S - 2, S * 0.3 + 1.6)
box(72, 20, 2, S * 0.7, S - 2, S * 0.7 + 1.6)
# via (m1-m2) and via2 (m2-m3) stacks with legal pads at a few points, connecting m2 wires down
# and up (multi-layer nets)
for (x1, y1, x2, y2) in random.sample(m2, min(12, len(m2))):
    cx = round((x1 + x2) / 2 * 200) / 200; cy = round((y1 + 1.0) * 200) / 200
    if cy + 0.5 > y2:
        continue
    box(68, 20, cx - 0.16, cy - 0.16, cx + 0.16, cy + 0.16)     # met1 pad (via.4a/5a)
    box(68, 44, cx - 0.075, cy - 0.075, cx + 0.075, cy + 0.075)   # via 0.15
    box(69, 20, cx - 0.16, cy - 0.16, cx + 0.16, cy + 0.16)     # met2 pad (m2.4/5)
for (x1, y1, x2, y2) in random.sample(m2, min(12, len(m2))):
    cx = round((x1 + x2) / 2 * 200) / 200; cy = round((y2 - 1.0) * 200) / 200
    if cy - 0.5 < y1:
        continue
    box(69, 20, cx - 0.19, cy - 0.19, cx + 0.19, cy + 0.19)     # met2 pad (via2.4/5)
    box(69, 44, cx - 0.10, cy - 0.10, cx + 0.10, cy + 0.10)     # via2 0.2
    box(70, 20, cx - 0.17, cy - 0.17, cx + 0.17, cy + 0.17)     # met3 pad (m3.4)
# L-shaped met3 polygons
for i in range(6):
    x = 10 + i * (S - 20) / 6.0; y0 = S * 0.85
    pts = [(x, y0), (x + 6, y0), (x + 6, y0 + 0.4), (x + 0.4, y0 + 0.4), (x + 0.4, y0 + 4), (x, y0 + 4)]
    top.shapes(L(70, 20)).insert(pya.Polygon([pya.Point(U(a), U(b)) for a, b in pts]))
# glass opening
box(76, 20, S * 0.1, S * 0.1, S * 0.1 + 20, S * 0.1 + 20)
ly.write(out)
print("wrote %s: %.0f um die, seed %d" % (out, S, seed))
