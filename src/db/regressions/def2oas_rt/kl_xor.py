# KLayout (Python) per-layer XOR of two layouts, hierarchical (deep) mode.
#   klayout -b -r kl_xor.py -rd a=A.oas -rd b=B.gds [-rd top_a=NAME] [-rd top_b=NAME] [-rd ignore=81/14,235/4]
#           [-rd threads=8] [-rd labels=1]
# Prints one line per layer "L/D  area_a area_b xor_area xor_polygons" and "XOR RESULT: PASS|FAIL".
# With labels=1 the text labels of the top cells are compared as (layer, string, x, y) multisets.
import sys
import pya

g = globals()
pa, pb = g.get("a"), g.get("b")
ignore = set(x for x in str(g.get("ignore", "")).split(",") if x)
threads = int(g.get("threads", 8))


def load(path, top):
    ly = pya.Layout()
    ly.read(path)
    if top:
        c = ly.cell(top)
    else:
        tops = [c for c in ly.top_cells()]
        c = tops[0] if len(tops) == 1 else max(tops, key=lambda c: c.child_instances())
    return ly, c


la, ca = load(pa, g.get("top_a"))
lb, cb = load(pb, g.get("top_b"))
if abs(la.dbu - lb.dbu) > 1e-12:
    print("dbu differs: %g vs %g" % (la.dbu, lb.dbu))


def layers(ly):
    return {"%d/%d" % (ly.get_info(i).layer, ly.get_info(i).datatype): i for i in ly.layer_indexes()}


ma, mb = layers(la), layers(lb)
dsa = pya.DeepShapeStore()
dsa.threads = threads
dsb = pya.DeepShapeStore()
dsb.threads = threads
fail = 0
for key in sorted(set(ma) | set(mb), key=lambda s: tuple(int(x) for x in s.split("/"))):
    if key in ignore:
        continue
    ra = pya.Region(ca.begin_shapes_rec(ma[key]), dsa) if key in ma else pya.Region()
    rb = pya.Region(cb.begin_shapes_rec(mb[key]), dsb) if key in mb else pya.Region()
    if ra.is_empty() and rb.is_empty():
        continue
    if la.dbu != lb.dbu:
        rb = rb.transformed(pya.ICplxTrans(lb.dbu / la.dbu))
    x = ra ^ rb
    n = x.count()
    print("%-8s area_a=%.6f area_b=%.6f xor_area=%.6f xor_polys=%d %s" % (
        key, ra.area() * la.dbu ** 2, rb.area() * la.dbu ** 2, x.area() * la.dbu ** 2, n, "OK" if n == 0 else "DIFF"))
    sys.stdout.flush()
    if n:
        fail += 1
        for k, p in enumerate(x.each()):
            if k >= 3:
                break
            print("    e.g. %s" % p)

if int(g.get("labels", 0)):
    def texts(ly, c):
        out = []
        for i in ly.layer_indexes():
            info = ly.get_info(i)
            for s in c.shapes(i).each():
                if s.is_text():
                    out.append((info.layer, info.datatype, s.text_string, s.text_pos.x, s.text_pos.y))
        return sorted(out)
    ta, tb = texts(la, ca), texts(lb, cb)
    if ta != tb:
        fail += 1
        sa, sb = set(ta), set(tb)
        print("LABELS DIFF: %d vs %d; only in a: %s; only in b: %s" % (len(ta), len(tb), sorted(sa - sb)[:5], sorted(sb - sa)[:5]))
    else:
        print("LABELS OK (%d)" % len(ta))

print("XOR RESULT: %s (%d layer(s) differ)" % ("PASS" if fail == 0 else "FAIL", fail))
