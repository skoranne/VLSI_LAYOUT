#!/usr/bin/env python3
# File   : check_dxf.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Check the DXF reader (db_dxf2oas --loops) against the exact truth of each case
#          (dxfgen.py). Per layer:
#   LOOPS   loop count and the nesting-depth histogram match the truth;
#   AREA    |A_flat - A_true| <= perimeter * (tol + sqrt(2)/2)   (chord sagitta + rounding);
#   VERTEX  every flattened vertex lies within sqrt(2)/2 dbu (+1e-6) of the true boundary
#           (vertices are sampled on the curve, then rounded to the dbu grid);
#   CHORD   every chord midpoint lies within tol + sqrt(2)/2 dbu of the true boundary.
# Distances are point-to-polyline distances against a dense sampling of the exact pieces
# (sampling error <= 1e-3 dbu, added to the bounds).
#
#   check_dxf.py DIR [--exe db_dxf2oas] [--tol 1] [--dbu 0.001]
import argparse
import glob
import json
import math
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dxfgen import piece_points  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.normpath(os.path.join(HERE, '..', '..', 'db', 'db_dxf2oas'))
R2 = math.sqrt(2) / 2


def read_loops(path):
    loops = []
    with open(path) as f:
        while True:
            h = f.readline()
            if not h:
                break
            _, layer, depth, n = h.split()
            pts = np.array([list(map(int, f.readline().split())) for _ in range(int(n))], dtype=np.float64)
            loops.append((layer, int(depth), pts))
    return loops


def _n_samples(pc, scale):
    """Samples so that the sampled polyline is within 1e-3 dbu of the exact piece."""
    if pc[0] == 'line':
        return max(1, int(math.ceil(math.hypot(pc[2][0] - pc[1][0], pc[2][1] - pc[1][1]) * scale / 200.0)))
    if pc[0] == 'conic':
        u, v = pc[2], pc[3]
        R = max(math.hypot(*u), math.hypot(*v)) * scale
        dt = 2 * math.acos(max(-1.0, 1 - 1e-3 / R)) if R > 1e-3 else math.pi
        return max(8, int(math.ceil(abs(pc[5] - pc[4]) / dt)))
    pts = piece_points(pc, 256)
    ln = sum(math.hypot(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1]) for i in range(256)) * scale
    return max(256, int(math.ceil(ln / 2.0)))


def sample_layer(pieces, scale):
    """Dense polyline samples (dbu) of every exact piece, as segment arrays."""
    A, B = [], []
    for pc in pieces:
        P = np.array(piece_points(pc, _n_samples(pc, scale)), dtype=np.float64) * scale
        A.append(P[:-1]); B.append(P[1:])
    return np.concatenate(A), np.concatenate(B)


def dist_to_segments(Q, A, B, k=12):
    """Distance from each point of Q to the polyline segments A-B: exact point-segment
    distances to the segments starting or ending at the k nearest sample points."""
    from scipy.spatial import cKDTree
    S = np.concatenate([A, B])
    tree = cKDTree(S)
    _, idx = tree.query(Q, k=min(k, len(S)))
    idx = np.atleast_2d(idx)
    n = len(A)
    seg = np.where(idx >= n, idx - n, idx)                  # segment whose start or end it is
    D = B - A
    a, d = A[seg], D[seg]
    l2 = np.maximum(np.sum(d * d, axis=2), 1e-300)
    u = np.clip(np.sum((Q[:, None, :] - a) * d, axis=2) / l2, 0, 1)
    p = a + u[:, :, None] * d
    return np.sqrt(np.min(np.sum((Q[:, None, :] - p) ** 2, axis=2), axis=1))


def check_case(exe, dxf, tol, dbu):
    base = dxf[:-4]
    truth = json.load(open(base + '.truth.json'))
    loops_txt = base + '.loops.txt'
    r = subprocess.run([exe, dxf, base + '.oas', '--tol', str(tol), '--dbu', str(dbu), '--loops', loops_txt,
                        '--curvi', base + '.curvi'], capture_output=True, text=True)
    if r.returncode != 0:
        return [f'db_dxf2oas failed: {r.stderr.strip()[:300]}'], {}
    errs = []
    for ln in r.stdout.splitlines():
        if ln.startswith('WARNING') and 'fit-point' not in ln:
            errs.append(ln)
    scale = 1.0 / dbu                                   # um -> dbu (truth units are um)
    loops = read_loops(loops_txt)
    info = {}
    for layer, L in truth['layers'].items():
        mine = [lp for lp in loops if lp[0] == layer]
        hist = {}
        for _, d, _ in mine:
            hist[str(d)] = hist.get(str(d), 0) + 1
        if len(mine) != L['loops'] or hist != L['depths']:
            errs.append(f'LOOPS {layer}: got {len(mine)} {hist}, want {L["loops"]} {L["depths"]}')
        a_flat = 0.0
        per = 0.0
        for _, d, P in mine:
            x, y = P[:, 0], P[:, 1]
            a_flat += 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))
            per += float(np.sum(np.hypot(np.roll(x, -1) - x, np.roll(y, -1) - y)))
        a_true = L['area'] * scale * scale
        bound = per * (tol + R2) + 1e-6 * abs(a_true)
        info[layer] = dict(area_flat=a_flat, area_true=a_true, err=a_flat - a_true, bound=bound,
                           vertices=int(sum(len(P) for _, _, P in mine)))
        if truth.get('exact_area', True) and abs(a_flat - a_true) > bound:
            errs.append(f'AREA {layer}: flat {a_flat:.1f} true {a_true:.1f} err {a_flat - a_true:.1f} > {bound:.1f}')
        pieces = [pc for lp in truth['loops'] if lp['layer'] == layer for pc in lp['pieces']]
        if not pieces or not mine:
            continue
        A, B = sample_layer(pieces, scale)
        V = np.concatenate([P for _, _, P in mine])
        M = np.concatenate([(P + np.roll(P, -1, axis=0)) / 2 for _, _, P in mine])
        dv = dist_to_segments(V, A, B)
        dm = dist_to_segments(M, A, B)
        info[layer].update(vdist=float(dv.max()), cdist=float(dm.max()))
        if dv.max() > R2 + 2e-3:
            errs.append(f'VERTEX {layer}: max distance {dv.max():.4f} dbu > {R2 + 2e-3:.4f}')
        if dm.max() > tol + R2 + 2e-3:
            errs.append(f'CHORD {layer}: max midpoint distance {dm.max():.4f} dbu > {tol + R2 + 2e-3:.4f}')
    extra = set(lp[0] for lp in loops) - set(truth['layers'])
    if extra:
        errs.append(f'LOOPS unexpected layers {sorted(extra)}')
    return errs, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('--exe', default=EXE)
    ap.add_argument('--tol', type=float, default=1.0)
    ap.add_argument('--dbu', type=float, default=0.001)
    a = ap.parse_args()
    fails = 0
    files = sorted(glob.glob(os.path.join(a.dir, '*.dxf')))
    for dxf in files:
        errs, info = check_case(a.exe, dxf, a.tol, a.dbu)
        name = os.path.basename(dxf)[:-4]
        if errs:
            fails += 1
            print(f'[FAIL] {name}')
            for e in errs[:12]:
                print('    ' + e)
        else:
            s = ' '.join(f'{k}:v={v["vertices"]},dA={v["err"]:+.0f}/{v["bound"]:.0f},vd={v.get("vdist", 0):.3f},cd={v.get("cdist", 0):.3f}'
                         for k, v in info.items())
            print(f'[PASS] {name} {s}')
    print(f'== dxf: {len(files) - fails}/{len(files)} cases pass ==')
    sys.exit(min(fails, 125))


if __name__ == '__main__':
    main()
