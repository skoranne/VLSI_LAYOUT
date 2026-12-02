# klayout -b -r kl_morph_check.py -rd aug=AUG.oas -rd res=DIR -rd layers="1 2" -rd dists="0.25 1"
# Compares MAGPARSER outputs (DIR/L<L>_<op>[_<k>].oas, layer 1/0) with KLayout:
#   g = sized(d), s = sized(-d), ou = sized(d).sized(-d), uo = sized(-d).sized(d)  (mode 2)
#   bn = bbox - A : EXACT (no new vertices), plus exact checks bn & A == 0, (bn | A) ^ bbox == 0
import pya, os
ly = pya.Layout(); ly.read(aug); t = ly.top_cells()[0]; dbu = ly.dbu
def reg(l, d=0):
    li = ly.find_layer(l, d); return pya.Region(t.begin_shapes_rec(li)) if li is not None else pya.Region()
def ours(p):
    if not os.path.exists(p): return None
    o = pya.Layout(); o.read(p); li = o.find_layer(1, 0)
    if li is None: return pya.Region()
    r = pya.Region()
    for c in o.top_cells(): r.insert(pya.Region(c.begin_shapes_rec(li)))
    return r
def cmp(tag, R, M, exact=False):
    if M is None: print("KLMORPH %s MISSING" % tag); return
    x = R ^ M; xa = x.area()
    w1 = x.sized(-1).area() if xa else 0; w2 = x.sized(-2).area() if xa else 0
    md = max([max(p.bbox().width(), p.bbox().height()) for p in x.each()] or [0])
    v = "OK" if xa == 0 else ("THIN" if exact and w1 == 0 else ("OK" if (not exact and w1 == 0) else "BAD"))
    print("KLMORPH %s kl_area=%d our_area=%d xor_area=%d xor_polys=%d xor_wide1=%d xor_wide2=%d xor_maxdim=%d %s" %
          (tag, R.area(), M.merged().area(), xa, x.count(), w1, w2, md, v))
for L in [int(v) for v in layers.split()]:
    A = reg(L).merged(); B = reg(L + 100)
    M = ours(os.path.join(res, "L%d_bn.oas" % L))
    cmp("L%d bn" % L, B - A, M, exact=True)
    if M is not None:
        def vv(X): return "OK" if X.is_empty() else ("THIN" if X.sized(-1).is_empty() else "BAD")
        raw = reg(L); ov = sum(p.area() for p in raw.each()) - A.area()
        print("KLMORPH L%d input_overlap area=%d INFO" % (L, ov))
        print("KLMORPH L%d bn_and_A area=%d %s" % (L, (M & A).area(), vv(M & A)))
        X = (M + A).merged() ^ B
        print("KLMORPH L%d bn_or_A_xor_B area=%d %s" % (L, X.area(), vv(X)))
    for k, ds in enumerate(dists.split()):
        d = int(round(float(ds) / dbu))
        g = A.sized(d); s = A.sized(-d)
        for nm, R in (("g", g), ("s", s), ("ou", g.sized(-d)), ("uo", s.sized(d))):
            cmp("L%d %s d=%s" % (L, nm, ds), R, ours(os.path.join(res, "L%d_%s_%d.oas" % (L, nm, k))))
        # second step alone: KLayout applied to OUR intermediate (separates per-op error from amplification)
        og = ours(os.path.join(res, "L%d_g_%d.oas" % (L, k))); os_ = ours(os.path.join(res, "L%d_s_%d.oas" % (L, k)))
        if og is not None: cmp("L%d ou_step d=%s" % (L, ds), og.merged().sized(-d), ours(os.path.join(res, "L%d_ou_%d.oas" % (L, k))))
        if os_ is not None: cmp("L%d uo_step d=%s" % (L, ds), os_.merged().sized(d), ours(os.path.join(res, "L%d_uo_%d.oas" % (L, k))))
# KLayout's own inclusion properties (to tell semantics from bugs)
for L in [int(v) for v in layers.split()]:
    A = reg(L).merged()
    for ds in dists.split():
        d = int(round(float(ds) / dbu)); ou = A.sized(d).sized(-d); uo = A.sized(-d).sized(d)
        for nm, X in (("A-ou", A - ou), ("uo-A", uo - A), ("uo-ou", uo - ou)):
            print("KLSELF L%d d=%s %s area=%d wide1=%d" % (L, ds, nm, X.area(), X.sized(-1).area()))
