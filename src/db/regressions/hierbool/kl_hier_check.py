# KLayout ground truth for the hierarchical Boolean engine: flat KLayout op on the input vs the
# flattened hierarchical output (XOR must be empty).
# klayout -b -r kl_hier_check.py -rd inp=in.oas -rd outp=out.oas -rd op=AND -rd a=66/20 -rd b=65/20 -rd o=100/0 -rd top=NAME
import pya, sys
def L(ly, s):
    l, d = [int(x) for x in s.split('/')]
    return ly.layer(l, d)
li = pya.Layout(); li.read(inp)
lo = pya.Layout(); lo.read(outp)
ti = li.cell(top); to = lo.cell(top)
ra = pya.Region(ti.begin_shapes_rec(L(li, a))); rb = pya.Region(ti.begin_shapes_rec(L(li, b)))
ref = {'AND': ra & rb, 'OR': ra + rb, 'NOT': ra - rb, 'XOR': ra ^ rb}[op]
ref.merge()
got = pya.Region(to.begin_shapes_rec(L(lo, o))) if to else pya.Region()
got.merge()
x = ref ^ got
print("KLCHECK op=%s top=%s ref_area=%d hier_area=%d xor_area=%d xor_polys=%d %s" % (op, top, ref.area(), got.area(), x.area(), x.count(), "OK" if x.is_empty() else "MISMATCH"))
