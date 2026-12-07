#!/usr/bin/env python3
"""Write big.mag for t13_alias_banded: 80000 disjoint boxes on m1, 20000 on m2 (each m2 box
overlaps one m1 box), enough for compact layers and banded execution."""
import sys
out = sys.argv[1] if len(sys.argv) > 1 else 'big.mag'
with open(out, 'w') as f:
    f.write('magic\ntech sky130A\ntimestamp 0\n<< m1 >>\n')
    for i in range(80000):
        x = (i % 400) * 20
        y = (i // 400) * 20
        f.write('rect %d %d %d %d\n' % (x, y, x + 10, y + 10))
    f.write('<< m2 >>\n')
    for i in range(20000):
        x = (i % 200) * 40 + 5
        y = (i // 200) * 40 + 5
        f.write('rect %d %d %d %d\n' % (x, y, x + 12, y + 3))
    f.write('<< end >>\n')
