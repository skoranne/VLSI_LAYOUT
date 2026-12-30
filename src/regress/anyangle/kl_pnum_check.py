# KLayout (Python, 0.28+) check of TRAPBOOL.exe -pnum output (any-angle polygon numbering).
#   klayout -b -r kl_pnum_check.py -rd fout=OUT.oas -rd pnum=PREFIX -rd ops=OR,AND -rd out=1000
# For op k: KLayout merges our output layer out+k-1 (min_coherence on: pieces that touch only
# in a point stay apart, the PNUM rule) and every merged polygon is keyed by its lowest-then-leftmost vertex.
#   polys_kl / polys_ours   polygon counts
#   key_miss                our polygons without a KLayout polygon at the same key (and vice versa)
#   area_diff               polygons with the same key but a different 2A (KLayout's merge snaps
#                           vertices lying within a pixel of another edge; 0 at multiples of 90)
#   bbox_diff               polygons with the same key but a different bounding box
import pya, csv

ly = pya.Layout(); ly.read(fout)
base = int(out)
for k, op in enumerate(ops.split(',')):
    li = ly.find_layer(base + k, 0)
    R = pya.Region()
    if li is not None:
        for t in ly.top_cells():
            R.insert(pya.Region(t.begin_shapes_rec(li)))
    # two polygons that meet only in their lowest-leftmost vertex have the same key: the k-th
    # polygon at a key, in the order of the bounding boxes, is keyed (x, y, k)
    def keyed(rows):
        d, cnt = {}, {}
        for (x, y, v) in sorted(rows, key=lambda t: (t[0], t[1], t[2][1:], t[2][0])):
            k = cnt.get((x, y), 0); cnt[(x, y)] = k + 1
            d[(x, y, k)] = v
        return d
    rows = []
    R.min_coherence = True
    for p in R.merged().each():
        pts = [(pt.y, pt.x) for pt in p.each_point_hull()]
        y, x = min(pts)
        b = p.bbox()
        rows.append((x, y, (p.area2(), b.left, b.bottom, b.right, b.top)))
    kl = keyed(rows)
    rows = []
    with open("%s_%s.csv" % (pnum, op)) as f:
        for r in csv.DictReader(f):
            rows.append((int(r["vx"]), int(r["vy"]), (int(r["area2"]), int(r["x1"]), int(r["y1"]), int(r["x2"]), int(r["y2"]))))
    ours = keyed(rows)
    miss = sum(1 for key in ours if key not in kl) + sum(1 for key in kl if key not in ours)
    adiff = sum(1 for key in ours if key in kl and kl[key][0] != ours[key][0])
    bdiff = sum(1 for key in ours if key in kl and kl[key][1:] != ours[key][1:])
    amax = max([abs(kl[key][0] - ours[key][0]) for key in ours if key in kl] or [0])
    print("KLPNUM op=%s polys_kl=%d polys_ours=%d key_miss=%d area_diff=%d area_diff_max=%d bbox_diff=%d" %
          (op, len(kl), len(ours), miss, adiff, amax, bdiff), flush=True)
