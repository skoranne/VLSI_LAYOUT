# File   : gen_tsv_hbm.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Generate hierarchical TSV/HBM-like curvilinear stress designs as OASIS.
#   klayout -b -r gen_tsv_hbm.py -rd out=DIR
# Produces tsv_hbm.oas (hierarchical) and tsv_hbm_flat.oas (flattened reference).
#
# Layers (layer/datatype):
#   10/0  TSV_CU      copper pillars (circles + octagons, overlapping)
#   11/0  TSV_LINER   liner rings around pillars (annulus-like via hole)
#   12/0  HBM_UBUMP   micro-bump pads (rotated squares + circles)
#   13/0  HBM_REDIR   redistribution / routing (curvilinear-ish long shapes)
#   14/0  DIELECTRIC  dielectric keepout (large squares partially cut by pillars)
#   15/0  KEEPOUT     merged keepout target layer
#
# Hierarchy:
#   TSV_UNIT  - one TSV pillar + liner ring
#   TSV_ARRAY - 4x4 array of TSV_UNIT with pitch
#   HBM_UNIT  - ubump pair + local redir
#   HBM_TILE  - 3x3 array of HBM_UNIT
#   TOP       - places TSV_ARRAY and HBM_TILE instances (overlapping regions) + dielectric
import math, os, pya

out = globals().get('out', '.')
os.makedirs(out, exist_ok=True)

ly = pya.Layout()
ly.dbu = 0.001  # 1 nm
def L(n): return ly.layer(n, 0)

def circle(cx, cy, r, n=64):
    pts = []
    for i in range(n):
        a = 2.0 * math.pi * i / n
        pts.append(pya.Point(int(round(cx + r * math.cos(a))), int(round(cy + r * math.sin(a)))))
    return pya.SimplePolygon(pts)

def octagon(cx, cy, r):
    pts = []
    for i in range(8):
        a = math.pi / 8.0 + math.pi * i / 4.0
        rr = r / math.cos(math.pi / 8.0)
        pts.append(pya.Point(int(round(cx + rr * math.cos(a))), int(round(cy + rr * math.sin(a)))))
    return pya.SimplePolygon(pts)

def ring(cx, cy, ro, ri, n=64):
    # approximate annulus as outer polygon with hole inserted as two contours via Region
    outer = pya.Region(circle(cx, cy, ro, n))
    inner = pya.Region(circle(cx, cy, ri, n))
    return (outer - inner)

def rect(cx, cy, w, h):
    hw, hh = w // 2, h // 2
    return pya.Box(cx - hw, cy - hh, cx + hw, cy + hh)

def rot_square(cx, cy, s, ang_deg):
    a = math.radians(ang_deg)
    h = s / 2.0
    cs, sn = math.cos(a), math.sin(a)
    corners = [(-h, -h), (h, -h), (h, h), (-h, h)]
    pts = [pya.Point(int(round(cx + x * cs - y * sn)), int(round(cy + x * sn + y * cs))) for x, y in corners]
    return pya.SimplePolygon(pts)

# --- TSV_UNIT ---
tsv = ly.create_cell('TSV_UNIT')
# copper pillar: circle plus a slightly offset octagon (curvilinear overlap)
tsv.shapes(L(10)).insert(circle(0, 0, 2500, 72))
tsv.shapes(L(10)).insert(octagon(400, 200, 1800))
# liner ring
liner = ring(0, 0, 3200, 2600, 72)
for p in liner.each():
    tsv.shapes(L(11)).insert(p)
# local keepout square (will be cut by dielectric ops later)
tsv.shapes(L(14)).insert(rect(0, 0, 7000, 7000))

# --- TSV_ARRAY ---
tsv_arr = ly.create_cell('TSV_ARRAY')
pitch = 9000
for ix in range(4):
    for iy in range(4):
        t = pya.Trans(pya.Point(ix * pitch, iy * pitch))
        tsv_arr.insert(pya.CellInstArray(tsv.cell_index(), t))

# --- HBM_UNIT ---
hbm = ly.create_cell('HBM_UNIT')
# ubump pad: rotated square union circle
b1 = pya.Region(rot_square(0, 0, 3200, 22.5))
b2 = pya.Region(circle(300, -200, 1700, 64))
pad = (b1 + b2).merged()
for p in pad.each():
    hbm.shapes(L(12)).insert(p)
# second bump
b3 = pya.Region(rot_square(5000, 0, 3000, -15.0))
b4 = pya.Region(circle(4800, 300, 1600, 64))
pad2 = (b3 + b4).merged()
for p in pad2.each():
    hbm.shapes(L(12)).insert(p)
# redistribution arc-like polyline approximated as wide polygon
pts = []
cx, cy, r0, r1 = 2500, 0, 2200, 2800
for i in range(33):
    a = math.pi * i / 32.0
    pts.append(pya.Point(int(round(cx + r0 * math.cos(a))), int(round(cy + r0 * math.sin(a)))))
for i in range(32, -1, -1):
    a = math.pi * i / 32.0
    pts.append(pya.Point(int(round(cx + r1 * math.cos(a))), int(round(cy + r1 * math.sin(a)))))
hbm.shapes(L(13)).insert(pya.SimplePolygon(pts))

# --- HBM_TILE ---
hbm_tile = ly.create_cell('HBM_TILE')
hp = 12000
for ix in range(3):
    for iy in range(3):
        # stagger alternate rows for overlap/cut variety
        ox = (hp // 3) if (iy % 2 == 1) else 0
        hbm_tile.insert(pya.CellInstArray(hbm.cell_index(), pya.Trans(pya.Point(ix * hp + ox, iy * hp))))

# --- TOP ---
top = ly.create_cell('TOP')
# place TSV arrays
top.insert(pya.CellInstArray(tsv_arr.cell_index(), pya.Trans(pya.Point(0, 0))))
top.insert(pya.CellInstArray(tsv_arr.cell_index(), pya.Trans(pya.Point(42000, 6000))))
# place HBM tiles overlapping TSV region to force boolean interaction
top.insert(pya.CellInstArray(hbm_tile.cell_index(), pya.Trans(pya.Point(8000, 5000))))
top.insert(pya.CellInstArray(hbm_tile.cell_index(), pya.Trans(pya.Point(30000, -2000))))
# dielectric plate with circular cutouts merged in
die = pya.Region(rect(35000, 20000, 90000, 70000))
for cx in (10000, 22000, 34000, 46000, 58000):
    for cy in (5000, 17000, 29000, 41000):
        die = die - pya.Region(circle(cx, cy, 2600, 72))
for p in die.each():
    top.shapes(L(14)).insert(p)
# explicit keepout seed
top.shapes(L(15)).insert(rect(35000, 20000, 90000, 70000))

opt = pya.SaveLayoutOptions()
opt.format = 'OASIS'
opt.oasis_write_cblocks = True
ly.write(os.path.join(out, 'tsv_hbm.oas'), opt)

# flattened reference
ly2 = pya.Layout()
ly2.dbu = ly.dbu
top2 = ly2.create_cell('TOP')
# flatten by copying shapes with context
for li in ly.layer_indexes():
    info = ly.get_info(li)
    lo = ly2.layer(info.layer, info.datatype)
    reg = pya.Region(top.begin_shapes_rec(li))
    reg.merge()
    for p in reg.each():
        top2.shapes(lo).insert(p)
ly2.write(os.path.join(out, 'tsv_hbm_flat.oas'), opt)

# write pair manifest for tests
with open(os.path.join(out, 'pairs.txt'), 'w') as f:
    f.write('10/0:14/0\n12/0:13/0\n10/0:12/0\n14/0:11/0\n15/0:10/0\n')
print('GEN_TSV_HBM ok top=%s' % top.name)
