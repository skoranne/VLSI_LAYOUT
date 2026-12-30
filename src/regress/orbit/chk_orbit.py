# KLayout (Python) reference of the orbit regression: every result against KLayout's own Boolean.
#   klayout -b -r chk_orbit.py -rd IN=f.oas -rd DIR=outdir [-rd REF=dir]     exit 1 on a difference
import pya, sys, os
ly = pya.Layout(); ly.read(IN)
A = pya.Region(ly.top_cell().begin_shapes_rec(ly.layer(1, 0)))
B = pya.Region(ly.top_cell().begin_shapes_rec(ly.layer(2, 0)))
def rd(f):
    L = pya.Layout(); L.read(f); r = pya.Region()
    for li in L.layer_indexes():
        it = L.top_cell().begin_shapes_rec(li)
        while not it.at_end():
            r.insert(it.shape().polygon.transformed(it.trans()))
            it.next()
    return r
ref = (("and", A & B), ("or", A + B), ("not", A - B), ("xor", A ^ B), ("chain", A.merged()))
bad = 0
# INTERACT selects boxes of A, so its result depends on how A is cut into boxes: it lies between
# A & B and A, and with REF given it must equal the result of the run in REF (same cuts, no orbit)
f = os.path.join(DIR, "sel.oas")
if not os.path.exists(f):
    print("sel    missing"); bad += 1
else:
    got = rd(f)
    lo, hi = (A & B) - got, got - A
    msg = "sel    area %d, A & B outside it %d, outside A %d" % (got.area(), lo.area(), hi.area())
    if not lo.is_empty() or not hi.is_empty(): bad += 1
    if "REF" in globals():
        x = got ^ rd(os.path.join(REF, "sel.oas")); msg += ", XOR with the run without orbit %d" % x.area()
        if not x.is_empty(): bad += 1
    print(msg)
for name, r in ref:
    f = os.path.join(DIR, name + ".oas")
    if not os.path.exists(f):
        print("%-6s missing" % name); bad += 1; continue
    got = rd(f); x = r ^ got
    print("%-6s reference area %d, MAGPARSER area %d, XOR area %d" % (name, r.area(), got.area(), x.area()))
    if not x.is_empty(): bad += 1
print("ORBIT CHECK %s" % ("PASSED" if bad == 0 else "FAILED: %d" % bad))
sys.exit(1 if bad else 0)
