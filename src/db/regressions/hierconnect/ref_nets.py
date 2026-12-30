#!/usr/bin/env python3
# Reference for the hierarchical CONNECT regression, by pixels (numpy, scipy): the flat boxes of
# mk_hiernet_case.py are drawn into one bitmap per layer; a polygon is a 4-connected component of
# a layer (boxes that meet only in a point are different polygons: the PNUM rule); a cut
# joins the routing polygons of the layers next to it that it shares a pixel with.
#   ref_nets.py case_flat.txt   ->  "polygons=N nets=M p1=.. p2=.. p3=.. p4=.. p5=.."
import sys
import numpy as np
from scipy import ndimage

rows = np.loadtxt(sys.argv[1], dtype=np.int64, ndmin=2)
x0, y0 = rows[:, 1].min(), rows[:, 2].min()
W, H = int(rows[:, 3].max() - x0), int(rows[:, 4].max() - y0)
lab, cnt = [], []
for k in range(1, 6):
    m = np.zeros((H, W), dtype=bool)
    for _, a, b, c, d in rows[rows[:, 0] == k]:
        m[b - y0:d - y0, a - x0:c - x0] = True
    l, n = ndimage.label(m)          # default structure: 4-connected
    lab.append(l); cnt.append(n)
off = np.concatenate(([0], np.cumsum(cnt)))
par = np.arange(off[-1] + 1)
def find(a):
    while par[a] != a:
        par[a] = par[par[a]]; a = par[a]
    return a
for c in (1, 3):
    for r in (c - 1, c + 1):
        both = (lab[c] > 0) & (lab[r] > 0)
        pairs = np.unique(np.stack((lab[c][both] + off[c], lab[r][both] + off[r]), axis=1), axis=0)
        for a, b in pairs:
            a, b = find(a), find(b)
            if a != b: par[max(a, b)] = min(a, b)
nets = len({find(i) for i in range(1, off[-1] + 1)})
print("polygons=%d nets=%d %s" % (off[-1], nets, " ".join("p%d=%d" % (k + 1, cnt[k]) for k in range(5))))
