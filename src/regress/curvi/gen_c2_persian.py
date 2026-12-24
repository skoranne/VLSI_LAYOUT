#!/usr/bin/env python3
# File   : gen_c2_persian.py
# Purpose: The C2 version of a Persian design, and what is needed to check it independently.
#   gen_c2_persian.py DIR/NAME C2CURVE_EXE DXF2OAS_EXE [--tol 0.25] [--round 100]
# NAME.dxf -> db_dxf2oas --curvi -> C2CURVE.exe -> NAME_c2.dxf (one SPLINE per loop).  From the DXF
# text alone, with scipy (not our reader, not our evaluator), this writes the files that
# run_persian.sh expects of a design: NAME_c2.loops.json (flattening), .truth.json (area by exact
# integration), .layermap; and checks
#   C2     degree 3, simple interior knots, and position, tangent and second derivative agree at the seam
#   dist   every point of the curves is within tol + 1.5 dbu of the original design's own flattening
#          (which is within 1 dbu and rounded), except near the corners that were rounded
#   corner within the reach of the rounding, and at most 0.5 % of the length
# Exit status 1 on any failure.
import argparse
import json
import subprocess
import sys

import numpy as np
from scipy.interpolate import BSpline
from scipy.spatial import cKDTree


def splines(path):
    """[(layer, BSpline in dbu)] of the SPLINE entities."""
    L = open(path).read().split('\n')
    pairs = [(int(L[i]), L[i + 1].strip()) for i in range(0, len(L) - 1, 2)]
    out, cur = [], None
    for code, v in pairs + [(0, 'EOF')]:
        if code == 0:
            if cur:
                P = np.array([cur[10], cur[20]], float).T * 1000.0
                out.append((cur[8][0], BSpline(np.array(cur[40], float), P, int(cur[71][0]))))
            cur = {} if v == 'SPLINE' else None
        elif cur is not None:
            cur.setdefault(code, []).append(v)
    return out


def inside(p, poly):
    x, y = poly[:, 0], poly[:, 1]
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    m = (y > p[1]) != (y2 > p[1])
    return np.count_nonzero(p[0] < x[m] + (p[1] - y[m]) * (x2[m] - x[m]) / (y2[m] - y[m])) % 2 == 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base'); ap.add_argument('c2curve'); ap.add_argument('dxf2oas')
    ap.add_argument('--tol', type=float, default=0.25)
    ap.add_argument('--round', type=float, default=100.0)
    a = ap.parse_args()
    b, o = a.base, a.base + '_c2'
    subprocess.run([a.dxf2oas, b + '.dxf', o + '.src.oas', '--curvi', o + '.curvi'], check=True, stdout=subprocess.DEVNULL)
    r = subprocess.run([a.c2curve, o + '.curvi', '-tol', str(a.tol), '-round', str(a.round), '-dxf', o + '.dxf'],
                       stdout=subprocess.PIPE, universal_newlines=True)
    print(r.stdout.split('\n')[0])
    if r.returncode:
        sys.exit('GENC2 FAIL fit')
    src, S = json.load(open(b + '.loops.json'))['layers'], splines(o + '.dxf')
    bad, layers, truth = [], {}, {}
    if len(S) != sum(len(v['loops']) for v in src.values()):
        bad.append('loops %d' % len(S))
    for name, L in src.items():
        dense, corner = [], []
        for loop in L['loops']:
            P = np.array(loop, float); Q = np.roll(P, -1, 0); B = P - np.roll(P, 1, 0); F = Q - P
            turn = np.abs(np.arctan2(B[:, 0] * F[:, 1] - B[:, 1] * F[:, 0], (B * F).sum(1)))
            corner.append(P[turn > 0.15])                    # a flattened arc turns less per vertex
            n = np.maximum(1, np.ceil(np.hypot(F[:, 0], F[:, 1]) / 2.0)).astype(int)
            f = (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)) / np.repeat(n, n)
            dense.append(np.repeat(P, n, 0) + np.repeat(F, n, 0) * f[:, None])
        T, C = cKDTree(np.vstack(dense)), np.vstack(corner)
        C = cKDTree(C) if len(C) else None
        loops, area, per, near, total = [], [], [], 0.0, 0.0
        for s in [s for l, s in S if l == name]:
            u = np.unique(s.t); h = np.diff(u)
            inner = s.t[4:-4]
            if s.k != 3 or len(np.unique(inner)) != len(inner):
                bad.append(name + ' knots')
            for d in range(3):
                e = s(u[-1], d) - s(u[0], d)
                if np.hypot(*e) > 1e-6 * (1 + np.hypot(*s(u[0], d))):
                    bad.append('%s seam derivative %d: %g' % (name, d, np.hypot(*e)))
            # area by 3-point Gauss, exact for x y' of cubics
            g = np.array([0.5 - np.sqrt(0.15), 0.5, 0.5 + np.sqrt(0.15)]); w = np.array([5, 8, 5]) / 18.0
            t = (u[:-1, None] + h[:, None] * g).ravel(); W = (h[:, None] * w).ravel()
            c0 = s(u[0]); p, d1 = s(t) - c0, s(t, 1)
            area.append(0.5 * np.sum(W * (p[:, 0] * d1[:, 1] - p[:, 1] * d1[:, 0])))
            sp = np.hypot(d1[:, 0], d1[:, 1]); per.append(np.sum(W * sp))
            # distance: points at 12 places per span
            f = np.arange(12) / 12.0
            t = (u[:-1, None] + h[:, None] * f).ravel(); X = s(t)
            dist = T.query(X)[0]
            far = dist > a.tol + 1.5 + 0.6                   # 0.6: points of the reference are up to 2 apart
            if far.any():
                if C is None:
                    bad.append('%s off by %.2f' % (name, dist.max()))
                else:
                    # a fillet reaches R / sin(half the opening) from the corner; needle tips are cut
                    # where the sides allow it
                    if (C.query(X[far])[0] > 40 * a.round).any():
                        bad.append('%s off by %.2f away from corners' % (name, dist[far].max()))
                    near += np.sum(np.repeat(h / 12, 12)[far])
            total += u[-1] - u[0]
            # flattening of our own: chord error 0.9 dbu from the second derivative at the span ends
            k = np.maximum(1, np.ceil(h * np.sqrt(np.maximum(np.hypot(*s(u[:-1], 2).T), np.hypot(*s(u[1:] - 1e-9, 2).T)) / 7.2))).astype(int)
            f = (np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)) / np.repeat(k, k)
            q = np.rint(s(np.repeat(u[:-1], k) + np.repeat(h, k) * f)).astype(int)
            q = q[np.any(q != np.roll(q, 1, 0), 1)]
            loops.append(q)
        if near > 0.005 * total:
            bad.append('%s: %.3g of the length changed' % (name, near / total))
        depth = [int(sum(inside(q[0], r) for j, r in enumerate(loops) if j != i)) for i, q in enumerate(loops)]
        layers[name] = {'layer': L['layer'], 'loops': [q.tolist() for q in loops], 'depth': depth}
        truth[name] = {'layer': L['layer'], 'area': float(sum((-1) ** d * abs(x) for d, x in zip(depth, area))),
                       'perimeter': float(sum(per)), 'loops': len(loops)}
        print('GENC2 %-8s loops=%d spans=%d area=%.1f rounded=%.2g%% of the length' %
              (name, len(loops), sum(len(s.t) - 7 for l, s in S if l == name), truth[name]['area'], 100 * near / total))
    json.dump({'layers': layers}, open(o + '.loops.json', 'w'))
    json.dump({'name': o, 'tol_dbu': 1.0, 'layers': truth}, open(o + '.truth.json', 'w'), indent=1)
    open(o + '.layermap', 'w').write(open(b + '.layermap').read())
    for x in bad:
        print('GENC2 BAD ' + x)
    print('GENC2 RESULT ' + ('FAIL' if bad else 'PASS'))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
