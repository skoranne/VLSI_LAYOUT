# gdstk version of src/db/regressions/multibeam/mk_mbw_case.py (KLayout is not on the Mac):
# 20 um pad, 100 nm lines, contact, any-angle triangle, 3x3 array, second layer 11/0 to be ignored.
# usage: python3 mk_mbw_case_gdstk.py out.oas
import gdstk, sys
lib = gdstk.Library(unit=1e-6, precision=1e-9)
top = lib.new_cell("TOP"); sub = lib.new_cell("SUB")
top.add(gdstk.rectangle((0, 0), (20, 20), layer=10))
for i in range(5): top.add(gdstk.rectangle((30 + i * 0.4, 0), (30 + i * 0.4 + 0.1, 20), layer=10))
top.add(gdstk.rectangle((45, 10), (45.1, 10.1), layer=10))
top.add(gdstk.Polygon([(50, 0), (55, 0), (50, 5)], layer=10))
top.add(gdstk.rectangle((0, 0), (0.01, 0.01), layer=11))
sub.add(gdstk.rectangle((0, 0), (1, 1), layer=10))
top.add(gdstk.Reference(sub, (60, 0), columns=3, rows=3, spacing=(2, 2)))
lib.write_oas(sys.argv[1])
