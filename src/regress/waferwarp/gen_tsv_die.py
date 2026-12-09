#!/usr/bin/env python3
"""TSV test die for the waferwarp regression (gdstk; 1 dbu = 1 nm).

  gen_tsv_die.py OUT.oas

10 x 10 mm die. Layer 1/0: die outline (sets the design extent). Layer 2/0: TSVs, 10 um
squares on a 40 um pitch, in four 3 x 3 mm blocks centred in the die quadrants
(75 x 75 = 5625 per block). Drawn TSV area 22500 x 100 um^2 = 2.25e6 um^2, die-average
density f = 0.0225, block density 1/16 = 0.0625, 0 elsewhere. The TSV array is one cell
placed by an array reference per block, so the reader's flatten is exercised too.
"""
import sys
import gdstk

out = sys.argv[1]
lib = gdstk.Library(unit=1e-6, precision=1e-9)
via = lib.new_cell('TSV10')
via.add(gdstk.rectangle((0, 0), (10, 10), layer=2, datatype=0))
top = lib.new_cell('TSVDIE')
top.add(gdstk.rectangle((0, 0), (10000, 10000), layer=1, datatype=0))
for cx in (2500, 7500):
    for cy in (2500, 7500):
        x0, y0 = cx - 1500 + 15, cy - 1500 + 15     # 75 x 40 um = 3000 um block, TSV centred in its cell
        top.add(gdstk.Reference(via, (x0, y0), columns=75, rows=75, spacing=(40, 40)))
lib.write_oas(out) if out.endswith('.oas') else lib.write_gds(out)
print('wrote', out)
