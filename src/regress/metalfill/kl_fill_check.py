# Independent KLayout check of a metal fill (db_metalfill / exec metalfill), per layer:
#   klayout -b -r kl_fill_check.py -rd orig=design.oas -rd fill=fill.oas -rd merged=merged.oas \
#       [-rd csv=PREFIX] [-rd layers=met1,..] [-rd keep=met1:0.5,met2:0.5,...]
# fill.oas holds the fill on L/28 (met1 36/28, met2 41/28, met3 34/28, met4 51/28, met5 59/28, li1 56/28);
# merged.oas is the flat copy written with merged_drawn=1 (fill on the drawn L/20).
#   LVS        the fill neither overlaps nor touches any shape of its layer (all datatypes) or the cut
#              below (L-1/44); with the keepout, Euclidean separation_check(conductors, keep) is empty
#   DRC        fill width / space (notches included) / area / hole area / 5 nm grid, inside the die
#   IR         merged L/20 == original L/20 + fill (XOR empty): no drawn shape was changed
#   density    every 700/70 window of (L/20 + fill) recomputed here equals PREFIX_<layer>_after.csv
import pya, csv as _csv, os

RULES = {  # name: gds, fill layer, width, space, area, hole (um / um^2), default keepout
    "li1": (67, 56, 0.17, 0.17, 0.0561, 0.0, 0.4),
    "met1": (68, 36, 0.14, 0.14, 0.083, 0.14, 0.5),
    "met2": (69, 41, 0.14, 0.14, 0.0676, 0.14, 0.5),
    "met3": (70, 34, 0.30, 0.30, 0.24, 0.20, 0.6),
    "met4": (71, 51, 0.30, 0.30, 0.24, 0.20, 0.6),
    "met5": (72, 59, 1.60, 1.60, 4.0, 0.14, 1.6),
}
lays = (globals().get("layers") or "met1,met2,met3,met4,met5").split(",")
kp = {}
for t in (globals().get("keep") or "").split(","):
    if ":" in t:
        a, b = t.split(":"); kp[a] = float(b)

def load(p):
    ly = pya.Layout(); ly.read(p); return ly
lo, lf, lm = load(orig), load(fill), load(merged)
dbu = lo.dbu
def reg(ly, l, d=None):
    r = pya.Region()
    top = ly.top_cell()
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        if info.layer == l and (d is None or info.datatype == d):
            r.insert(top.begin_shapes_rec(li))
    r.merge(); return r
die = reg(lo, 235, 4)
if die.is_empty():
    die = pya.Region(lo.top_cell().bbox())
U = lambda um: int(round(um / dbu))
fails = 0
for name in lays:
    g, fl, w, s, a, h, kdef = RULES[name]
    k = kp.get(name, kdef)
    F = reg(lf, fl, 28)
    C = reg(lo, g) + reg(lo, g - 1, 44)
    C.merge()
    checks = []
    checks.append(("lvs_overlap_or_touch", F.interacting(C).count()))
    checks.append(("keepout<%.3f" % k, F.separation_check(C, U(k)).count()))
    checks.append(("width<%.3f" % w, F.width_check(U(w)).count()))
    checks.append(("space<%.3f" % s, F.space_check(U(s)).count()))
    checks.append(("area<%.4f" % a, sum(1 for p in F.each() if p.area() * dbu * dbu < a - 1e-12)))
    if h > 0:
        checks.append(("hole<%.3f" % h, sum(1 for p in F.holes().each() if p.area() * dbu * dbu < h - 1e-12)))
    checks.append(("offgrid", F.grid_check(U(0.005), U(0.005)).count()))
    checks.append(("outside_die", (F - die).count()))
    checks.append(("in_glass_halo", F.interacting(reg(lo, 76, 20).sized(U(2.5) - 1)).count()))
    D0 = reg(lo, g, 20)
    M20 = reg(lm, g, 20)
    checks.append(("drawn_changed(xor)", (M20 ^ (D0 + F)).count()))
    bad = [c for c in checks if c[1] != 0]
    print("KLFILL %-5s fill_polygons=%d fill_area=%.1f um2 %s -> %s" % (
        name, F.count(), F.area() * dbu * dbu, " ".join("%s=%d" % c for c in checks), "ok" if not bad else "FAIL"))
    fails += len(bad)
    pre = globals().get("csv")
    if pre and os.path.exists("%s_%s_after.csv" % (pre, name)):
        DM = D0 + F; DM.merge()
        nw = 0; worst = 0.0
        with open("%s_%s_after.csv" % (pre, name)) as fh:
            for row in _csv.DictReader(fh):
                x0, y0, x1, y1 = (U(float(row[c])) for c in ("x0_um", "y0_um", "x1_um", "y1_um"))
                box = pya.Box(x0, y0, x1, y1)
                d = (DM & pya.Region(box)).area() / float(box.area())
                worst = max(worst, abs(d - float(row["density"])))
                nw += 1
        ok = worst < 2e-6
        print("KLFILL %-5s density windows=%d max|ours-klayout|=%.2e -> %s" % (name, nw, worst, "ok" if ok else "FAIL"))
        fails += 0 if ok else 1
print("KLFILL RESULT %s (%d failed checks)" % ("PASS" if fails == 0 else "FAIL", fails))
