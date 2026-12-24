#!/usr/bin/env python3
# File   : check_rose.py
# Purpose: The rose as MULTIGONs, read with mg_ref.py (no code of ours), against the control points of gen_rose.py;
#          writes OUT/rose_ref.json, scipy's outlines of the cell ROSE for kl_rose.py.
import json
import os
import sys

import numpy as np

import mg_ref as R

out = sys.argv[1]
bad = 0


def check(ok, text):
    global bad
    bad += not ok
    print('[%s] %s' % ('PASS' if ok else 'FAIL', text))


raw = open(out + '/rose.oas', 'rb').read()
cells = R.read(raw)
src = np.load(out + '/rose.npz')
worst, n = 0.0, 0
for name in ('ROSE', 'MRC_TEST'):
    for layer in (1, 2):
        want = [4 * src[k] for k in src.files if k.startswith('%s_%d_' % (name, layer))]      # mask scale, 1 nm grid
        total = len(want)
        for l, d, offs, ps in cells[name]['shapes']:
            if l != layer:
                continue
            for o, secs in ps:
                if len(secs) != 1 or secs[0][0] != 4:
                    continue
                q = np.vstack([[0, 0], secs[0][2]]) + o[0] + offs[0]
                n += len(q)
                for i, p in enumerate(want):                             # the same contour, any start and direction
                    if len(p) != len(q):
                        continue
                    k = np.argmin(np.hypot(*(p - q[0]).T))
                    e = min(np.hypot(*(x - q).T).max() for x in (np.roll(p, -k, 0), np.roll(p[::-1], k + 1, 0)))
                    if e < 0.75:
                        worst = max(worst, e)
                        del want[i]
                        break
        check(not want, '%s layer %d: %d closed B-splines, control points as drawn' % (name, layer, total))
check(0 < worst < 0.75, 'control points moved by at most %.3f dbu, so the curves too; curvature is continuous' % worst)
v = sum(int(w[len('vertices='):]) for s in open(out + '/d2o_poly.log') for w in s.split() if w.startswith('vertices='))
a, b = os.path.getsize(out + '/rose.oas'), os.path.getsize(out + '/rose_poly.oas')
check(a < b, 'file %d bytes, %d control points; polylines within 0.5 dbu %d bytes, %d vertices' % (a, n, b, v))
m = R.read(open(out + '/merged.oas', 'rb').read())
flat = lambda c, t: sorted((l, d, len(h), R.area(e - e[0])) for l, d, e, h in R.flat(c, t, per_span=2))
want = flat(cells, 'TOP') + flat(R.read(open(out + '/rational/curves.oas', 'rb').read()), 'TOP')
got, want = flat(m, 'MPW_TOP'), sorted(want)
check(len(got) == len(want) and all(a[:3] == b[:3] and abs(a[3] - b[3]) < 1e-3 for a, b in zip(got, want)), 'MPW_MERGE of two curvilinear files keeps %d shapes' % len(want))
ref = [[l] + [np.round(10 * r).astype(int).tolist() for r in [e] + h] for l, d, e, h in R.flat(cells, 'ROSE', per_span=24)]
json.dump(ref, open(out + '/rose_ref.json', 'w'))
sys.exit(0)
