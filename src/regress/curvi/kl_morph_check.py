# klayout -b -r kl_morph_check.py -rd aug=AUG.oas -rd res=DIR -rd layers="1 2" -rd dists="0.25 1"
# Compares MAGPARSER outputs (DIR/L<L>_<op>[_<k>].oas, layer 1/0) with KLayout:
#   g = sized(d), s = sized(-d), ou = sized(d).sized(-d), uo = sized(-d).sized(d)  (mode 2)
#   bn = bbox - A : EXACT (no new vertices), plus exact checks bn & A == 0, (bn | A) ^ bbox == 0
import pya, os
ly = pya.Layout(); ly.read(aug); t = ly.top_cells()[0]; dbu = ly.dbu
def reg(l, d=0):
    li = ly.find_layer(l, d); return pya.Region(t.begin_shapes_rec(li)) if li is not None else pya.Region()
HERE = globals().get("here", os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else ".")
exec(open(os.path.join(HERE, "kl_loops.py")).read())
exec(open(os.path.join(HERE, "kl_ears.py")).read())
LAYOUTS = {}
def ours(p):
    if not os.path.exists(p): return None
    o = pya.Layout(); o.read(p); LAYOUTS[p] = o
    return loops_region(o)
def cmp(tag, R, M, exact=False, env=None):
    # env = (X, op): op is monotone; when the strict comparison fails, accept the result if it lies in
    # the KLayout envelope op(X sized -1) <= ours <= op(X sized +1) up to 1 dbu ("ENV"): the 1-dbu input
    # uncertainty of snap rounding (KLayout's merge of the trapezoid output moves sub-dbu ears and gaps).
    if M is None: print("KLMORPH %s MISSING" % tag); return
    x = R ^ M; xa = x.area()
    w1 = x.sized(-1).area() if xa else 0; w2 = x.sized(-2).area() if xa else 0
    md = max([max(p.bbox().width(), p.bbox().height()) for p in x.each()] or [0])
    v = "OK" if xa == 0 else ("THIN" if exact and w1 == 0 else ("OK" if (not exact and w1 == 0) else "BAD"))
    if v == "BAD" and env is not None:
        X, op = env; Mm = M.merged()
        if isinstance(X, str):      # a loop file: shift every exact loop on its own (no merge first)
            lo, hi = loops_shifted(LAYOUTS[X], -1), loops_shifted(LAYOUTS[X], 1)
        else:
            lo, hi = X.sized(-1), X.sized(1)
        viol = (op(lo) - Mm) + (Mm - op(hi))
        ew1 = viol.sized(-1).area()
        if ew1 == 0: v = "ENV"
        else: v = "BAD env_wide1=%d" % ew1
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
    fa = os.path.join(res, "L%d_A.oas" % L)
    Ax = ours(fa)
    if Ax is not None:
        x = (Ax ^ A); print("KLMORPH L%d union_vs_kl xor_area=%d wide1=%d INFO" % (L, x.area(), x.sized(-1).area()))
    for k, ds in enumerate(dists.split()):
        d = int(round(float(ds) / dbu))
        g = A.sized(d); s = A.sized(-d)
        env = {"g": (A, lambda X: X.sized(d)), "s": (A, lambda X: X.sized(-d))}
        # g_raw / s_raw: KLayout on its own merge of the raw shapes; ou / uo: KLayout's composite
        for nm, R in (("g_raw", g), ("s_raw", s), ("ou", g.sized(-d)), ("uo", s.sized(d))):
            cmp("L%d %s d=%s" % (L, nm, ds), R, ours(os.path.join(res, "L%d_%s_%d.oas" % (L, nm.split("_")[0], k))), env=env.get(nm.split("_")[0]))
        # g / s: KLayout sizing of OUR exact union of A (the same input the engine sizes)
        if Ax is not None:
            Ae = deear(Ax)
            cmp("L%d g d=%s" % (L, ds), Ae.sized(d), ours(os.path.join(res, "L%d_g_%d.oas" % (L, k))), env=(fa, lambda X: X.sized(d)))
            cmp("L%d s d=%s" % (L, ds), Ae.sized(-d), ours(os.path.join(res, "L%d_s_%d.oas" % (L, k))), env=(fa, lambda X: X.sized(-d)))
        # second step alone: KLayout applied to OUR intermediate (separates per-op error from amplification)
        fg, fs = os.path.join(res, "L%d_g_%d.oas" % (L, k)), os.path.join(res, "L%d_s_%d.oas" % (L, k))
        og = ours(fg); os_ = ours(fs)
        if og is not None: cmp("L%d ou_step d=%s" % (L, ds), deear(og).sized(-d), ours(os.path.join(res, "L%d_ou_%d.oas" % (L, k))),
                               env=(fg, lambda X: X.sized(-d)))
        if os_ is not None: cmp("L%d uo_step d=%s" % (L, ds), deear(os_).sized(d), ours(os.path.join(res, "L%d_uo_%d.oas" % (L, k))),
                                env=(fs, lambda X: X.sized(d)))
# KLayout's own inclusion properties (to tell semantics from bugs)
for L in [int(v) for v in layers.split()]:
    A = reg(L).merged()
    for ds in dists.split():
        d = int(round(float(ds) / dbu)); ou = A.sized(d).sized(-d); uo = A.sized(-d).sized(d)
        for nm, X in (("A-ou", A - ou), ("uo-A", uo - A), ("uo-ou", uo - ou)):
            print("KLSELF L%d d=%s %s area=%d wide1=%d" % (L, ds, nm, X.area(), X.sized(-1).area()))
