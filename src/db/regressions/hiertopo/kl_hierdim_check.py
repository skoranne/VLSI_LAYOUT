# Independent KLayout cross-check of the hierarchical DIMENSIONAL checks (db_hierbool WIDTH /
# SPACE / ENCLOSURE).
#   klayout -b -r kl_hierdim_check.py -rd inp=case.oas -rd dir=OUTDIR -rd thr=3,5,8
# A = 1/0, B = 2/0 of inp (flattened by KLayout).  For every threshold d the union of our violating
# runs, read from OUTDIR/d_<OP>.oas layer 100 datatype k (flattened), must equal the union of
# the polygons of KLayout's edge pairs, with the projection metric:
#   WIDTH      A.width_check(d, projection)
#   SPACE      A.space_check(d, projection)          (notches included)
#   ENCLOSURE  A.enclosing_check(B, d, projection)     (A = outer, B = inner)
# Zero-length enclosure markers have no area, so they are not part of this XOR.  A partially
# shielded pair is kept whole by KLayout, our runs are per row / column, so each KLayout pair is
# reduced to the rows / columns whose straight gap lies in the marker's domain.
import pya, os

ly = pya.Layout(); ly.read(inp)
top = ly.top_cell()
def region(l, d):
    r = pya.Region(top.begin_shapes_rec(ly.layer(l, d))); r.merge(); return r
A, B = region(1, 0), region(2, 0)
WORLD = pya.Region(top.bbox().enlarged(1000, 1000))
P = pya.Metrics.Projection
ds = [int(x) for x in thr.split(",")]
_keep = []
def ours(op, k):
    o = pya.Layout(); o.read(os.path.join(dir, "d_%s.oas" % op)); _keep.append(o)
    r = pya.Region(o.top_cell().begin_shapes_rec(o.layer(100, k))); r.merge(); return r
fails = 0; n = 0
for op in ["WIDTH", "SPACE", "ENCLOSURE"]:
    if not os.path.exists(os.path.join(dir, "d_%s.oas" % op)):
        continue
    for k, d in enumerate(ds):
        if op == "WIDTH":
            ep = A.width_check(d, False, P)
        elif op == "SPACE":
            ep = A.space_check(d, False, P)
        else:
            ep = A.enclosing_check(B, d, False, P)
        # KLayout finds the pairs; a partially shielded pair is kept whole by KLayout, while a run
        # is per row / column.  Normalise: keep the part of each pair's rectangle whose straight
        # line between the two edges lies entirely in the marker's domain (material for WIDTH,
        # gap for SPACE, outer minus inner for ENCLOSURE).
        dom = A if op == "WIDTH" else (WORLD - A) if op == "SPACE" else (A - B)
        ref = pya.Region()
        for e in ep.each():
            r = e.normalized().polygon(0).bbox()
            if r.area() == 0:
                continue
            R = pya.Region(r)
            blk = R - dom
            horiz = e.first.dy() == 0        # horizontal edges: runs are vertical (columns)
            shadow = pya.Region()
            for b in blk.each():
                bb = b.bbox()
                shadow.insert(pya.Box(bb.left, r.bottom, bb.right, r.top) if horiz else pya.Box(r.left, bb.bottom, r.right, bb.top))
            ref.insert(R - shadow)
        ref.merge()
        mine = ours(op, k)
        x = (ref ^ mine).area()
        ok = x == 0
        n += 1
        print("KLDIM %-9s d=%-4d kl_pairs=%-6d kl_area=%-9d ours_area=%-9d xor=%d %s" %
              (op, d, ep.count(), ref.area(), mine.area(), x, "ok" if ok else "MISMATCH"))
        if not ok:
            fails += 1
print("KLDIM RESULT %s (%d checks, %d mismatches)" % ("PASS" if fails == 0 else "FAIL", n, fails))
