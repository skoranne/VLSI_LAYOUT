#!/usr/bin/env python3
# File   : gen_rose.py
# Purpose: The Persian rose of ../wafer_ilt after inverse lithography, its contours as periodic B-splines, and a
#          tile with known mask rule violations, placed as a small hierarchy with arrays, turns and mirrors.
#   gen_rose.py OUT      writes OUT.dxf (SPLINEs), OUT.layermap, OUT.npz (the control points before rounding)
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'wafer_ilt'))
import numpy as np
from gen_wafer_ilt import make_tile, spline, test_tile

out, size = sys.argv[1], 5000.0
_, mask, target, sec = make_tile(('ROSE', size, 40))
good, bad, lost = test_tile()
tiles = [('ROSE', mask, target), ('MRC_TEST', good + [l for _, ls in bad for l in ls], [l for _, ls in lost for l in ls])]
# name, x, y (um), turn, mirror, columns, rows
place = [('ROSE', 0, 0, 0, 1, 3, 2), ('ROSE', 20, 0, 90, 1, 1, 1), ('ROSE', 25, 5, 180, 1, 1, 1), ('ROSE', 20, 5, 0, -1, 1, 1),
         ('MRC_TEST', 20, 5, 0, 1, 1, 1), ('MRC_TEST', 30, 0, 90, 1, 1, 1)]
with open(out + '.dxf', 'w') as f:
    f.write('0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n13\n0\nENDSEC\n0\nSECTION\n2\nBLOCKS\n')
    for name, m, t in tiles:
        f.write('0\nBLOCK\n8\n0\n2\n%s\n70\n0\n10\n0\n20\n0\n' % name)
        f.writelines(spline(p, 'MASK') for p in m)
        f.writelines(spline(p, 'TARGET') for p in t)
        f.write('0\nENDBLK\n')
    f.write('0\nENDSEC\n0\nSECTION\n2\nENTITIES\n')
    for n, x, y, a, flip, c, r in place:
        f.write('0\nINSERT\n8\n0\n2\n%s\n10\n%g\n20\n%g\n41\n%d\n50\n%g\n70\n%d\n71\n%d\n44\n5\n45\n5\n' % (n, x, y, flip, a, c, r))
    f.write('0\nENDSEC\n0\nEOF\n')
open(out + '.layermap', 'w').write('MASK 1 0\nTARGET 2 0\n')
np.savez(out + '.npz', **{'%s_%d_%d' % (n, l, i): p for n, m, t in tiles for l, c in ((1, m), (2, t)) for i, p in enumerate(c)})
print('ROSE %d mask contours, %d control points; targets %d, %d; ILT %.1f s' % (len(mask), sum(map(len, mask)), len(target), sum(map(len, target)), sec))
