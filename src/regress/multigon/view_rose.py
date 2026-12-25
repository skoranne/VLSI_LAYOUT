#!/usr/bin/env python3
# File   : view_rose.py
# Purpose: A MAGVIEWER picture of rose.oas against one drawn from scipy's outlines.
#   view_rose.py OUT CELL      picture OUT/rose_CELL.ppm, the whole cell, 1400 x 1000
import sys

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

import mg_ref as R

out, cell = sys.argv[1:3]
im = np.array(Image.open('%s/rose_%s.ppm' % (out, cell))).astype(int)
part = im[19:946, 281:]                                          # the drawing area
white = (part > 245).all(2)                                      # the frame of the bounding box
ys, xs = np.flatnonzero(white.sum(1) > 300), np.flatnonzero(white.sum(0) > 150)
cells = R.read(open(out + '/rose.oas', 'rb').read())
shapes = R.flat(cells, cell, per_span=4)
p = np.vstack([e for _, _, e, _ in shapes])
lo, hi = np.floor(p.min(0)), np.ceil(p.max(0))
x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
S = 4                                                            # samples per pixel and direction
sx, sy = (x1 - x0) / (hi[0] - lo[0]), (y1 - y0) / (hi[1] - lo[1])
at = lambda r: [(S * (x0 + 0.5 + sx * (x - lo[0])), S * (y1 + 0.5 - sy * (y - lo[1]))) for x, y in r]
want = {}
for l in (1, 2):
    m = Image.new('1', (S * part.shape[1], S * part.shape[0]))
    for k, _, e, holes in shapes:                                # shapes of the rose do not overlap
        if k == l:
            one = Image.new('1', m.size)
            d = ImageDraw.Draw(one)
            d.polygon(at(e), fill=1)
            for h in holes:
                d.polygon(at(h), fill=0)
            m.paste(1, mask=one)
    want[l] = np.array(m)
bg = np.array([20, 20, 26])
seen = (np.abs(part - bg).max(2) > 25) & ~ndimage.binary_dilation(white, iterations=2)
ref = want[1] | want[2]
full = ref.reshape(part.shape[0], S, part.shape[1], S)
# only pixels well inside or well outside count: 1 pixel of an edge may go either way
inside = ndimage.minimum_filter(full.min((1, 3)).astype(np.uint8), 3) > 0
outside = ndimage.maximum_filter(full.max((1, 3)).astype(np.uint8), 3) == 0
outside &= ~ndimage.binary_dilation(white, iterations=2)
inside &= ~ndimage.binary_dilation(white, iterations=2)
# shapes below 3 pixels are drawn as boxes, which may show at a corner
miss, extra = int((inside & ~seen).sum()), int((outside & seen).sum())
ok = miss == 0 and extra <= 5 and inside.sum() > 1000 and outside.sum() > 1000
if not ok:
    print('at', np.argwhere(inside & ~seen)[:5].tolist(), np.argwhere(outside & seen)[:5].tolist())
print('[%s] MAGVIEWER %s: %d pixels inside and %d outside of the curves as they must be%s' %
      ('PASS' if ok else 'FAIL', cell, inside.sum(), outside.sum(), '' if ok else ', missing %d, too many %d' % (miss, extra)))
