# Independent KLayout cross-check of the hierarchical POLYGON / EDGE predicates (db_hierbool
# AREA | PERIMETER | BBOX_MIN | BBOX_MAX | RECT | EDGE_LENGTH and NOT_*, --range lo,hi).
#   klayout -b -r kl_hierpred_check.py -rd inp=case.oas -rd dir=OUTDIR -rd spec="AREA:lo:hi,..."
# A = 1/0 of inp (flattened by KLayout), merged with min_coherence (polygons = 4-connected
# components, as PNUM).  OUTDIR/p_<OP>.oas layer 100/0 (flattened) must equal:
#   AREA       A.with_area(lo, hi)         PERIMETER  A.with_perimeter(lo, hi)
#   BBOX_MIN   A.with_bbox_min(lo, hi)     BBOX_MAX   A.with_bbox_max(lo, hi)
#   RECT       A.rectangles()              (lo, hi ignored)
#   EDGE_LENGTH  polygon edges with lo <= length < hi, as 1-unit strips on the interior side
# NOT_* : the complement among A's polygons / A's polygon edges.  hi = -1 means unbounded.
import pya, os
ly = pya.Layout(); ly.read(inp)
top = ly.top_cell()
A = pya.Region(top.begin_shapes_rec(ly.layer(1, 0))); A.min_coherence = True; A.merge()
P = pya.Region()
for p in A.each(): P.insert(p)
A = P; A.merged_semantics = False      # keep the 4-connected polygons (no re-merge)
_keep = []
def ours(op):
    o = pya.Layout(); o.read(os.path.join(dir, "p_%s.oas" % op)); _keep.append(o)
    r = pya.Region(o.top_cell().begin_shapes_rec(o.layer(100, 0))); r.merge(); return r
def strips(E):
    # KLayout hulls run clockwise: the interior is on the right of each edge
    r = pya.Region()
    for e in E.each():
        L = e.length(); ux, uy = e.d().x // L, e.d().y // L
        nv = pya.Vector(uy, -ux)
        r.insert(pya.Polygon([e.p1, e.p2, e.p2 + nv, e.p1 + nv]))
    r.merge(); return r
fails = 0; n = 0
for item in spec.split(","):
    op, lo, hi = item.split(":"); lo = int(lo); hi = int(hi)
    neg = op.startswith("NOT_"); base = op[4:] if neg else op
    HI = hi if hi >= 0 else None
    if base == "EDGE_LENGTH":
        E = A.edges(); E.merged_semantics = False
        sel = pya.Edges()
        for e in E.each():
            if (lo <= e.length() and (HI is None or e.length() < HI)) != neg: sel.insert(e)
        ref = strips(sel)
    else:
        if base == "AREA": s = A.with_area(lo, HI, neg)
        elif base == "PERIMETER": s = A.with_perimeter(lo, HI, neg)
        elif base == "BBOX_MIN": s = A.with_bbox_min(lo, HI, neg)
        elif base == "BBOX_MAX": s = A.with_bbox_max(lo, HI, neg)
        elif base == "RECT": s = A.non_rectangles() if neg else A.rectangles()
        ref = s.dup(); ref.merged_semantics = True; ref.merge()
    mine = ours(op)
    x = (ref ^ mine).area(); n += 1
    print("KLPRED %-16s [%d,%s) kl_area=%-9d ours_area=%-9d xor=%d %s" % (op, lo, hi if hi >= 0 else "inf", ref.area(), mine.area(), x, "ok" if x == 0 else "MISMATCH"))
    if x: fails += 1
print("KLPRED RESULT %s (%d checks, %d mismatches)" % ("PASS" if fails == 0 else "FAIL", n, fails))
