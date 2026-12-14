# sky130_cmp_metalfill.py -- SKY130 CMP pattern-density check and dummy metal fill (KLayout Python).
#
#   klayout -b -r sky130_cmp_metalfill.py -rd in=design.gds|oas [-rd out=fill.oas] [-rd report=rpt.txt]
#       [-rd layers=met1,met2,met3,met4] [-rd window_um=700] [-rd step_um=70] [-rd min_d=0.70]
#       [-rd max_d=1.0] [-rd target=0.72] [-rd extent=x0,y0,x1,y1] [-rd top=CELL] [-rd csv=prefix]
#       [-rd fill=1]
#
# Layers are selected by GDS number (SKY130: li1 67/20, met1 68/20 ... met5 72/20); `layers=` also
# takes explicit L/D pairs.  Defaults follow the SKY130 m1..m4 pattern-density rules (m*.pd.1 min
# 0.70, m*.pd.2a 700 um windows stepped by 70 um); li1/met5 have no pd rule, so give min_d for them.
#
# Density: exact area per step x step cell (pya Region.area(rect)), windows summed from cells;
# windows overhanging the extent are clipped and divided by their clipped area (same convention as
# MAGPARSER `exec density`, so the two are cross-checked by run_density_regression.sh).  The
# extent is `extent=` (um), else the top cell's prBoundary (235/4) if present, else the layer bbox.
#
# Fill (fill=1): per layer, a grid of legal tiles (size/gap per layer, >= min width/space/area),
# whole tiles only, kept `keep` um from existing metal (no slivers: a tile touching the keep-out
# is dropped, never trimmed), inside the extent.  Tiles are added per step cell, greedily, to the
# cells of windows below min_d (lowest window first) until each reaches `target`, and a tile is
# rejected if it would push any window containing it above max_d.  The report re-checks every
# window after fill.  Output: original layer + fill on datatype 99 (L/99) in `out`.
import pya
import math
import sys

G = globals()
def arg(k, d=None):
    return G[k] if k in G else d

RULES = {  # name: (layer, dt, tile_um, gap_um, keep_um, default_min)
    "li1":  (67, 20, 1.0, 0.5, 0.5, None),
    # m1..m4: 3 um tiles (<= 4 um max width after slotting, m*.11), fill pitch reaches 0.83 / 0.79
    "met1": (68, 20, 3.0, 0.3, 0.5, 0.70),
    "met2": (69, 20, 3.0, 0.3, 0.5, 0.70),
    "met3": (70, 20, 3.0, 0.4, 0.6, 0.70),
    "met4": (71, 20, 3.0, 0.4, 0.6, 0.70),
    "met5": (72, 20, 3.2, 1.6, 1.6, None),   # m5.1/m5.2 width/space 1.6, min area 4.0
}

inp = arg("in")
if not inp:
    print("usage: klayout -b -r sky130_cmp_metalfill.py -rd in=design.gds ...")
    sys.exit(2)
out = arg("out", "")
report = arg("report", "")
win = float(arg("window_um", "700"))
step = float(arg("step_um", "70"))
gmin = arg("min_d")
max_d = float(arg("max_d", "1.0"))
target_arg = arg("target")
do_fill = arg("fill", "0") == "1"
csv = arg("csv", "")

ly = pya.Layout()
ly.read(inp)
top = ly.cell(arg("top")) if arg("top") else ly.top_cell()
dbu = ly.dbu
S = int(round(step / dbu))
W = int(round(win / dbu))
if S <= 0 or W % S != 0:
    print("ERROR: window must be a positive multiple of step"); sys.exit(2)
M = W // S

sel = []
for tok in arg("layers", "met1,met2,met3,met4").split(","):
    tok = tok.strip()
    if tok in RULES:
        sel.append((tok,) + RULES[tok])
    elif "/" in tok:
        l, d = tok.split("/")
        sel.append((tok, int(l), int(d), 2.0, 0.5, 0.5, None))
    else:
        print("ERROR: unknown layer " + tok); sys.exit(2)

def extent_for(region):
    if arg("extent"):
        x0, y0, x1, y1 = [float(v) for v in arg("extent").split(",")]
        return pya.Box(int(round(x0 / dbu)), int(round(y0 / dbu)), int(round(x1 / dbu)), int(round(y1 / dbu))), "arg"
    li = ly.find_layer(235, 4)
    if li is not None:
        pr = pya.Region(top.begin_shapes_rec(li))
        if not pr.is_empty():
            return pr.bbox(), "prBoundary"
    return region.bbox(), "layer_bbox"

def cell_areas(region, ext, nx, ny):
    A = [[0] * nx for _ in range(ny)]
    for j in range(ny):
        for i in range(nx):
            c = pya.Box(ext.left + i * S, ext.bottom + j * S, min(ext.left + (i + 1) * S, ext.right),
                        min(ext.bottom + (j + 1) * S, ext.top))
            A[j][i] = region.area(c)
    return A

def windows(A, ext, nx, ny):
    mx, my = min(M, nx), min(M, ny)
    res = []
    for j in range(0, ny - my + 1):
        for i in range(0, nx - mx + 1):
            x0 = ext.left + i * S; y0 = ext.bottom + j * S
            x1 = min(ext.left + (i + mx) * S, ext.right); y1 = min(ext.bottom + (j + my) * S, ext.top)
            wa = (x1 - x0) * (y1 - y0)
            if wa <= 0:
                continue
            a = sum(A[jj][ii] for jj in range(j, j + my) for ii in range(i, i + mx))
            res.append((i, j, mx, my, a / wa, wa, (x0, y0, x1, y1)))
    return res

lines = ["design=%s top=%s dbu=%g window_um=%g step_um=%g max_d=%g" % (inp, top.name, dbu, win, step, max_d)]
outly = pya.Layout(); outly.dbu = dbu
otop = outly.create_cell(top.name + "_FILL")
fails = 0
for (name, L, D, tile, gap, keep, dmin_rule) in sel:
    li = ly.find_layer(L, D)
    region = pya.Region(top.begin_shapes_rec(li)) if li is not None else pya.Region()
    region.merge()
    dmin = float(gmin) if gmin is not None else dmin_rule
    if dmin is None:
        lines.append("layer=%s %d/%d SKIP (no SKY130 pd rule; pass -rd min_d=)" % (name, L, D)); continue
    target = float(target_arg) if target_arg is not None else min(max_d, dmin + 0.02)
    ext, src = extent_for(region)
    if ext.empty() or ext.width() <= 0 or ext.height() <= 0:
        lines.append("layer=%s %d/%d SKIP (empty layer and no extent)" % (name, L, D)); continue
    nx = (ext.width() + S - 1) // S; ny = (ext.height() + S - 1) // S
    A = cell_areas(region, ext, nx, ny)
    ws = windows(A, ext, nx, ny)
    if csv:
        with open("%s_%s.csv" % (csv, name), "w") as f:
            f.write("x0_um,y0_um,x1_um,y1_um,density\n")
            for w in ws:
                b = w[6]
                f.write("%.4f,%.4f,%.4f,%.4f,%.6f\n" % (b[0] * dbu, b[1] * dbu, b[2] * dbu, b[3] * dbu, w[4]))
    bad = [w for w in ws if w[4] < dmin or w[4] > max_d]
    lo = min(ws, key=lambda w: w[4]); hi = max(ws, key=lambda w: w[4])
    lines.append("layer=%s %d/%d extent=%s(%s) global=%.6f windows=%d bad=%d min=%.6f max=%.6f limits=%.2f..%.2f %s" % (
        name, L, D, src, ext.to_s(), region.area(ext) / ext.area(), len(ws), len(bad), lo[4], hi[4], dmin, max_d,
        "PASS" if not bad else "FAIL"))
    if not do_fill or not bad:
        fails += 1 if bad else 0
        continue
    # ---- fill: candidate tiles per cell
    T = int(round(tile / dbu)); P = int(round((tile + gap) / dbu)); K = int(round(keep / dbu))
    keepout = region.sized(K)
    grid = pya.Region()
    for yy in range(ext.bottom, ext.top - T + 1, P):
        for xx in range(ext.left, ext.right - T + 1, P):
            grid.insert(pya.Box(xx, yy, xx + T, yy + T))
    cand = grid.not_interacting(keepout)          # whole tiles only (no slivers)
    percell = {}
    for poly in cand.each():
        b = poly.bbox()
        i = (b.left - ext.left) // S; j = (b.bottom - ext.bottom) // S
        # a tile straddling a cell boundary is charged to every cell it touches
        percell.setdefault((i, j), []).append(b)
    def tile_cells(b):
        cs = []
        for j in range((b.bottom - ext.bottom) // S, (b.top - 1 - ext.bottom) // S + 1):
            for i in range((b.left - ext.left) // S, (b.right - 1 - ext.left) // S + 1):
                c = pya.Box(ext.left + i * S, ext.bottom + j * S, ext.left + (i + 1) * S, ext.bottom + (j + 1) * S)
                cs.append((i, j, (b & c).area()))
        return cs
    def win_of_cell(i, j):
        mx, my = min(M, nx), min(M, ny)
        return [(wi, wj) for wj in range(max(0, j - my + 1), min(j, ny - my) + 1)
                for wi in range(max(0, i - mx + 1), min(i, nx - mx) + 1)]
    wmap = {(w[0], w[1]): w for w in ws}
    wA = {k: w[4] * w[5] for k, w in wmap.items()}
    placed = []
    for w in sorted(bad, key=lambda w: w[4]):
        if w[4] >= dmin:
            continue
        key = (w[0], w[1])
        cells = [(i, j) for j in range(w[1], w[1] + w[3]) for i in range(w[0], w[0] + w[2])]
        for (i, j) in sorted(cells, key=lambda c: A[c[1]][c[0]]):
            if wA[key] / wmap[key][5] >= target:
                break
            lst = percell.get((i, j), [])
            while lst and wA[key] / wmap[key][5] < target:
                b = lst.pop()
                tc = tile_cells(b)
                hit = {}
                for (ci, cj, a) in tc:
                    for k in win_of_cell(ci, cj):
                        hit[k] = hit.get(k, 0) + a
                if any((wA[k] + a) / wmap[k][5] > max_d for k, a in hit.items()):
                    continue
                for k, a in hit.items():
                    wA[k] += a
                for (ci, cj, a) in tc:
                    A[cj][ci] += a
                placed.append(b)
    fill = pya.Region()
    for b in placed:
        fill.insert(b)
    ol = outly.layer(L, D); fl = outly.layer(L, 99)
    otop.shapes(ol).insert(region)
    otop.shapes(fl).insert(fill)
    after = region + fill
    A2 = cell_areas(after, ext, nx, ny)
    ws2 = windows(A2, ext, nx, ny)
    bad2 = [w for w in ws2 if w[4] < dmin or w[4] > max_d]
    lo2 = min(ws2, key=lambda w: w[4]); hi2 = max(ws2, key=lambda w: w[4])
    # legality of the fill itself (whole tiles, spacing to metal and to each other)
    viol_w = fill.width_check(min(T, int(round(0.14 / dbu)))).count()
    viol_s = (fill & region.sized(K - 1)).count()
    lines.append("  fill layer=%s tiles=%d fill_um2=%.3f after: bad=%d min=%.6f max=%.6f width_viol=%d keepout_viol=%d %s" % (
        name, len(placed), fill.area() * dbu * dbu, len(bad2), lo2[4], hi2[4], viol_w, viol_s,
        "PASS" if not bad2 else "FAIL (not enough room for legal fill)"))
    fails += 1 if (bad2 or viol_w or viol_s) else 0
if do_fill and out:
    outly.write(out)
    lines.append("fill_out=" + out)
lines.append("RESULT %s" % ("PASS" if fails == 0 else "FAIL %d" % fails))
txt = "\n".join(lines)
print(txt)
if report:
    with open(report, "w") as f:
        f.write(txt + "\n")
