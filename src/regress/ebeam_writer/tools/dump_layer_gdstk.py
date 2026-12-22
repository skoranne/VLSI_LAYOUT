# dump_layer_gdstk.py - flatten one layer of a GDS/OASIS with gdstk and write its polygons as
# axis-aligned rectangles (raw, possibly overlapping) for union_rects.jl.  Manhattan polygons are
# decomposed into horizontal slabs (even-odd scanline); a non-Manhattan polygon is replaced by
# its bounding box and counted.
#   python3 dump_layer_gdstk.py design.oas out.raw [layer=68] [datatype=20]
# Output (little-endian): "MBWRAW01", int64 n, int64 bbox xmin ymin xmax ymax (dbu), float64 dbu_um,
# then n x 4 int32 (xlo ylo xhi yhi) in dbu.
import sys, struct, time
import numpy as np
import gdstk
src, out = sys.argv[1], sys.argv[2]
layer = int(sys.argv[3]) if len(sys.argv) > 3 else 68
dt = int(sys.argv[4]) if len(sys.argv) > 4 else 20
t0 = time.time()
lib = gdstk.read_oas(src) if src.endswith(".oas") else gdstk.read_gds(src)
dbu_um = lib.precision / lib.unit
top = lib.top_level()[0]
(bx0, by0), (bx1, by1) = top.bounding_box()
polys = top.get_polygons(layer=layer, datatype=dt)
def slabs(a):
    """even-odd horizontal slab decomposition of a Manhattan polygon (integer vertices)"""
    n = len(a); ys = np.unique(a[:, 1]); out = []
    vert = [(a[i, 0], min(a[i, 1], a[(i + 1) % n, 1]), max(a[i, 1], a[(i + 1) % n, 1]))
            for i in range(n) if a[i, 0] == a[(i + 1) % n, 0] and a[i, 1] != a[(i + 1) % n, 1]]
    for y0, y1 in zip(ys[:-1], ys[1:]):
        ym = 0.5 * (y0 + y1)
        xs = sorted(x for (x, lo, hi) in vert if lo < ym < hi)
        for k in range(0, len(xs) - 1, 2):
            if xs[k + 1] > xs[k]:
                out.append((xs[k], y0, xs[k + 1], y1))
    return out
rows = []; nonman = 0; npoly = 0
R = np.empty((len(polys), 4), dtype=np.int64); k = 0
for p in polys:
    a = np.rint(p.points / dbu_um).astype(np.int64)
    if len(a) == 4:
        xs = np.unique(a[:, 0]); ys = np.unique(a[:, 1])
        if len(xs) == 2 and len(ys) == 2:
            R[k] = (xs[0], ys[0], xs[1], ys[1]); k += 1; continue
    man = all(a[i, 0] == a[i - 1, 0] or a[i, 1] == a[i - 1, 1] for i in range(len(a)))
    npoly += 1
    if man:
        rows.extend(slabs(a))
    else:
        nonman += 1
        rows.append((a[:, 0].min(), a[:, 1].min(), a[:, 0].max(), a[:, 1].max()))
R = np.vstack([R[:k], np.array(rows, dtype=np.int64).reshape(-1, 4)]).astype(np.int32)
k = len(R); bad = nonman
with open(out, "wb") as f:
    f.write(b"MBWRAW01")
    f.write(struct.pack("<q", k))
    f.write(struct.pack("<4q", *(int(round(v / dbu_um)) for v in (bx0, by0, bx1, by1))))
    f.write(struct.pack("<d", dbu_um))
    f.write(R.tobytes())
print(f"DUMP layer={layer}/{dt} top={top.name} bbox_um={bx0},{by0},{bx1},{by1} dbu_um={dbu_um} rects={k} polygons_decomposed={npoly} nonmanhattan_bbox={bad} t_s={time.time()-t0:.1f}")
sys.exit(0)
