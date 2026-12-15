# Independent KLayout cross-check of the hierarchical POLYGON / EDGE topological selectors.
#   klayout -b -r kl_hiertopo_check.py -rd inp=case.oas -rd dir=OUTDIR
# Reads A=1/0, B=2/0 of inp (flattened by KLayout) and, for every op with a KLayout equivalent,
# compares the KLayout result with OUTDIR/o_<OP>.oas layer 100/0 (written by db_hierbool, flattened
# here):
#   polygon ops: XOR area 0 and equal polygon count
#   edge ops:    our 1-unit interior-side strips vs strips built from KLayout's edges (XOR 0)
# Polygons follow the pixel model: corner-only contact does not connect (min_coherence = True).
import pya, os

ly = pya.Layout(); ly.read(inp)
top = ly.top_cell()
def region(l, d):
    r = pya.Region(top.begin_shapes_rec(ly.layer(l, d)))
    r.min_coherence = True
    r.merge()
    return r
A, B = region(1, 0), region(2, 0)

_keep = []
def ours(op):
    o = pya.Layout(); o.read(os.path.join(dir, "o_%s.oas" % op))
    _keep.append(o)                      # the region iterates the layout lazily: keep it alive
    r = pya.Region(o.top_cell().begin_shapes_rec(o.layer(100, 0)))
    r.merge()
    return r

def strips(edges):
    # KLayout region edges are oriented with the interior on the right
    out = pya.Region()
    for e in edges.each():
        x1, y1, x2, y2 = e.p1.x, e.p1.y, e.p2.x, e.p2.y
        if y1 == y2:
            lo, hi = min(x1, x2), max(x1, x2)
            out.insert(pya.Box(lo, y1 - 1, hi, y1) if x2 > x1 else pya.Box(lo, y1, hi, y1 + 1))
        else:
            lo, hi = min(y1, y2), max(y1, y2)
            out.insert(pya.Box(x1, lo, x1 + 1, hi) if y2 > y1 else pya.Box(x1 - 1, lo, x1, hi))
    return out

def interacting_any(a, b):   # contact of any kind (corner included), per polygon
    return a.interacting(b)

EA = A.edges()
EB = B.edges()
cases = {
    "INTERACT":      lambda: A.overlapping(B),
    "NOT_INTERACT":  lambda: A.not_overlapping(B),
    "INSIDE":        lambda: A.inside(B),
    "NOT_INSIDE":    lambda: A.not_inside(B),
    "COVEREDBY":     lambda: A.inside(B),
    "OUTSIDE":       lambda: A.not_interacting(B),
    "NOT_OUTSIDE":   lambda: A.interacting(B),
    "MEET":          lambda: A.interacting(B) - A.overlapping(B),
    "CUT":           lambda: A.overlapping(B) - A.inside(B),
    # a 4-connected B polygon inside A lies inside exactly one polygon of A (Lean inside_one_comp),
    # so "A polygons containing a B polygon" = A polygons overlapping B.inside(A).  (KLayout's
    # Region.covering uses its own polygon coherence and is not used here.)
    "CONTAINS":      lambda: A.overlapping(B.inside(A)),
    "NOT_CONTAINS":  lambda: A.not_overlapping(B.inside(A)),
    "COVERS":        lambda: A.overlapping(B.inside(A)),
    # edges: KLayout splits A's boundary into inside_part (B interior on both sides) and
    # outside_part (everything else, coincident edges included); edge AND gives coincident parts
    "INSIDE_EDGE":   lambda: ("E", EA.inside_part(B)),
    "NOT_INSIDE_EDGE": lambda: ("E", EA.outside_part(B)),
    "COINCIDENT_INSIDE_EDGE":  lambda: ("E", (EA & EB) & (A & B).edges()),
    "COINCIDENT_OUTSIDE_EDGE": lambda: ("E", (EA & EB) - (A & B).edges()),
    "OUTSIDE_EDGE":  lambda: ("E", EA.outside_part(B) - EB),
}
fails = 0; n = 0
for op, fn in cases.items():
    path = os.path.join(dir, "o_%s.oas" % op)
    if not os.path.exists(path):
        continue
    n += 1
    ref = fn()
    mine = ours(op)
    if isinstance(ref, tuple):
        rs = strips(ref[1]); rs.merge(); m2 = mine.dup(); m2.merge()
        x = (rs ^ m2).area()
        ok = x == 0
        print("KLCHECK %-24s edges kl_len=%d ours_len=%d xor=%d %s" % (op, ref[1].length(), m2.area(), x, "ok" if ok else "MISMATCH"))
    else:
        # Boolean results (e.g. CUT = overlapping - inside) come back without min_coherence: re-merge
        # so polygons that touch only at a corner are counted separately, as in the pixel model
        ref = ref.dup(); ref.min_coherence = True; ref.merge()
        m2 = mine.dup(); m2.min_coherence = True; m2.merge()
        x = (ref ^ m2).area()
        ok = x == 0 and ref.count() == m2.count()
        print("KLCHECK %-24s polys kl=%d ours=%d area kl=%d ours=%d xor=%d %s" % (op, ref.count(), m2.count(), ref.area(), m2.area(), x, "ok" if ok else "MISMATCH"))
    if not ok:
        fails += 1
print("KLCHECK RESULT %s (%d ops, %d mismatches)" % ("PASS" if fails == 0 else "FAIL", n, fails))
