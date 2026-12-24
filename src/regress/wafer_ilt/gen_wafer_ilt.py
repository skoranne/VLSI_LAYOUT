#!/usr/bin/env python3
# File   : gen_wafer_ilt.py
# Purpose: One mask layer of a full 10 mm x 10 mm chip as it looks after curvilinear ILT, drawn as a
#          Persian carpet.  Writes OUT.dxf (every shape a cubic SPLINE with continuous curvature, in
#          BLOCKs placed by INSERT arrays), OUT.layermap and OUT.json (what was drawn and what the
#          checks must find).
#   gen_wafer_ilt.py OUT [--chip-mm 10] [--tile-um 5] [--jobs 8]
#
# Tiles: Persian ornament (girih, shamseh, islimi, ...) and VLSI patterns (SRAM, contacts, routing, ...)
#   with 64 nm lines are the wafer targets.  Each unique tile goes through a small inverse lithography
#   run: gradient descent on the mask of an Abbe imaging model (193 nm, NA 1.35, annular source, in and
#   out of focus) from the target plus seeded assist features.  The mask is then repaired with discs of
#   radius REPAIR (so that width and space rules hold), and its contours become uniform periodic cubic
#   B-splines: the contour points are the control points, so curvature is continuous by construction.
#   Shapes stay MARGIN away from the tile edge.
# Chip: a map of tiles (borders, corner pieces, medallion, SRAM macros) and mm-long closed frames; the
#   tiles in the way of a frame are left out.
# Lengths here are nm on the wafer; the DXF is in um on the wafer.  The mask is 4 x larger.
import argparse
import json
import multiprocessing as mp
import os
import time

os.environ.setdefault('OMP_NUM_THREADS', '1')
import contourpy
import numpy as np
from scipy import fft, ndimage

PX, MARGIN, REPAIR = 8.0, 24.0, 14.0
SPECK, PIN = 45.0**2, 60.0**2                        # smaller shapes and holes are dropped
WAVE, NA, SIGMA, FOCUS = 193.0, 1.35, 0.75, 45.0
W = 64.0                                             # line width of the targets


# ---------------------------------------------------------------------------- targets (x, y in nm)
def line(f, w=W):
    """|distance to f = 0| < w / 2, to first order."""
    gy, gx = np.gradient(f, PX)
    return np.abs(f) < 0.5 * w * np.hypot(gx, gy)


def every(u, p, w=W):
    """Parallel lines u = p/2 mod p."""
    return np.abs(np.mod(u, p) - 0.5 * p) < 0.5 * w


def girih(x, y, n, p, w=W):
    r = np.zeros(x.shape, bool)
    for k in range(n):
        a = np.pi * k / n
        r |= every(x * np.cos(a) + y * np.sin(a) + 0.2 * p, p, w)
    return r


def rays(x, y):
    return np.hypot(x, y), np.arctan2(y, x)


def shamseh(x, y):
    r, t = rays(x, y)
    return every(r * (1 + 0.05 * np.cos(16 * t)) + 80, 190)


def rose(x, y):
    r, t = rays(x, y)
    m = np.zeros(x.shape, bool)
    for q, n in ((620, 6), (1250, 8), (1900, 12), (2450, 16)):
        m |= line(r - q * (0.72 + 0.28 * np.abs(np.cos(0.5 * n * t))))
        m |= line(r - 0.72 * q * (0.8 + 0.2 * np.cos(n * t)))
    return m | (r < 130)


def islimi(x, y):
    r, t = rays(x, y)
    return every(r - 4 * 195 * t / (2 * np.pi) + 60 * np.sin(6 * t), 195) & (r > 200) | (r < 90)


def scales(x, y):
    p, m = 560.0, np.zeros(x.shape, bool)
    for s in (0, 1):
        u, v = np.mod(x + s * p / 2, p) - p / 2, np.mod(y + s * p / 4, p / 2) - p / 8
        for q in (90, 250):
            m |= (np.abs(np.hypot(u, v) - q) < W / 2) & (v > -20)
    return m


def waves(x, y):
    return every(x + 110 * np.sin(2 * np.pi * y / 900), 175)


def khatam(x, y):
    return girih(x, y, 3, 430) | (girih(x + 215, y, 3, 430, 40) & girih(x, y + 100, 2, 430, 150))


def boxes(x, y, px, py, w, h, ox=0.0, oy=0.0):
    return (np.abs(np.mod(x + ox, px) - px / 2) < w / 2) & (np.abs(np.mod(y + oy, py) - py / 2) < h / 2)


def sram(x, y):
    return boxes(x, y, 420, 640, 70, 420) | boxes(x, y, 420, 640, 250, 70, 210, 320) | boxes(x, y, 420, 640, 80, 80, 210, 0)


def routing(x, y):
    rng, p = np.random.default_rng(7), 170.0
    k = np.floor(y / p).astype(int); k -= k.min()
    m = every(y, p)
    for j in range(k.max() + 1):
        row = k == j
        for c in rng.uniform(x.min(), x.max(), 3):
            m &= ~(row & (np.abs(x - c) < 75))
        if j < k.max():
            c = rng.uniform(x.min(), x.max())
            m |= (np.abs(x - c) < W / 2) & (y > (j + 0.5) * p + y.min()) & (y < (j + 1.5) * p + y.min())
    return m


TILES = {
    'GIRIH8': lambda x, y: girih(x, y, 4, 520), 'GIRIH10': lambda x, y: girih(x, y, 5, 640),
    'KHATAM': khatam, 'SHAMSEH': shamseh, 'ROSE': rose, 'ISLIMI': islimi, 'SCALES': scales, 'WAVES': waves,
    'SRAM': sram, 'ROUTING': routing, 'GRATING': lambda x, y: every(x, 150),
    'CONTACT': lambda x, y: boxes(x, y, 160, 160, 76, 76), 'VIA_ISO': lambda x, y: boxes(x, y, 420, 420, 84, 84),
    'ISO_LINE': lambda x, y: every(y, 640), 'STRAP': lambda x, y: every(x, 900, 380), 'FILL': lambda x, y: boxes(x, y, 520, 520, 300, 300),
}


# ---------------------------------------------------------------------------- inverse lithography
def pupils(n):
    f = fft.fftfreq(n, PX).astype(np.float32)
    fx, fy = np.meshgrid(f, f)
    out = []
    for z in (0.0, FOCUS):
        row = []
        k = 8 if z else 4                            # in focus the opposite point gives the same image
        for a in np.pi * (np.arange(k) + 0.5) / 4:
            q2 = (fx + SIGMA * NA / WAVE * np.cos(a))**2 + (fy + SIGMA * NA / WAVE * np.sin(a))**2
            row.append(((q2 < (NA / WAVE)**2) * np.exp(-1j * np.pi * WAVE / 1.44 * z * q2)).astype(np.complex64))
        out.append(row)
    return out


def ilt(target, keep, steps):
    """Mask field (> 0: clear) whose image prints the target."""
    P = pupils(target.shape[0])
    d = ndimage.distance_transform_edt(~target) * PX
    m = np.where(target, 1.0, 0.0) + 0.9 * ((d > 84) & (d < 132)) + 0.8 * ((d > 208) & (d < 252))
    th = (4.0 * ndimage.gaussian_filter(m, 1.0) - 2.0).astype(np.float32)
    v, th0, assist = np.zeros_like(th), th.copy(), d > 64
    z = target.astype(np.float32)
    for it in range(steps):
        M = 1 / (1 + np.exp(-3 * th)) * keep
        F = fft.fft2(M.astype(np.float32))
        E = [fft.ifft2(p * F) for p in P[it % 2]]
        img = sum(np.abs(e)**2 for e in E) / len(E)
        R = 1 / (1 + np.exp(-30 * (img - 0.24)))
        g = ((R - z) * R * (1 - R)).astype(np.float32)
        s = sum(fft.ifft2(np.conj(p) * fft.fft2(g * e)) for p, e in zip(P[it % 2], E)).real
        s = ndimage.gaussian_filter(s * M * (1 - M), 0.8)
        v = 0.8 * v - s / (np.abs(s).max() + 1e-12) + 0.5 * (th0 - th) * assist   # an assist stays unless it prints
        th = np.clip(th + 0.5 * v, -3, 3)
    return ndimage.gaussian_filter(th, 1.2) + np.where(keep, 0.0, -9.0)


def specks(m, px):
    """The pixels of the shapes and holes that are too small."""
    out = np.zeros_like(m)
    for flip, least in ((False, SPECK), (True, PIN)):
        lab, k = ndimage.label(m ^ flip)
        small = ndimage.sum_labels(np.ones(m.shape), lab, np.arange(k + 1)) * px * px < least
        small[0] = False
        out |= small[lab]
    return out


def repair(m, px, keep):
    """Open and close with discs until both leave (almost) nothing to do; drop specks and pinholes."""
    def grow(a, r):
        return ndimage.distance_transform_edt(~a) * px <= r

    def shrink(a, r):
        return ndimage.distance_transform_edt(a) * px > r
    for _ in range(4):
        m = grow(shrink(m, REPAIR), REPAIR) & keep
        m = shrink(grow(m, REPAIR), REPAIR) | m
    m = grow(shrink(m, REPAIR), REPAIR) & keep
    return m ^ specks(m, px)


def contours(m, px, x0, step, blur):
    """Control points of the closed contours of a bitmap (pixel centres x0 + i px)."""
    s = ndimage.distance_transform_edt(m) - ndimage.distance_transform_edt(~m)
    s = ndimage.gaussian_filter(s, blur)
    bad = specks(s > 0, px)                          # smoothing closes a thin channel: a new pinhole
    inner = np.zeros_like(bad)
    e = int(MARGIN / px)
    inner[e:-e, e:-e] = True
    for hole in (False, True):
        near = ndimage.binary_dilation(bad & ((s <= 0) == hole), iterations=2) & inner
        s = np.where(near, np.maximum(s, 1.0) if hole else np.minimum(s, -1.0), s)
    out = []
    for c in contourpy.contour_generator(z=s).lines(0.0):
        c = c[:-1] * px + x0
        e = np.hypot(*(np.roll(c, -1, 0) - c).T)
        n = max(8, int(round(e.sum() / step)))
        u = np.concatenate([[0], np.cumsum(e)])
        q = np.arange(n) * u[-1] / n
        c = np.vstack([c, c[:1]])
        out.append(np.stack([np.interp(q, u, c[:, 0]), np.interp(q, u, c[:, 1])], 1))
    return out


def make_tile(job):
    name, size, steps = job
    t0 = time.time()
    n = int(round(size / PX))
    c = (np.arange(n) + 0.5) * PX - size / 2
    x, y = np.meshgrid(c, c)
    edge = size / 2 - np.maximum(np.abs(x), np.abs(y))
    target = TILES[name](x, y) & (edge > 64)
    target = ndimage.binary_opening(target, np.ones((5, 5)))
    th = ilt(target, edge > MARGIN, steps)
    px = PX / 2                                      # the repair works on half pixels
    c2 = (np.arange(2 * n) + 0.5) * px
    q = np.stack(np.meshgrid(c2, c2, indexing='ij')) / PX - 0.5
    fine = ndimage.map_coordinates(th, q, order=1, mode='nearest') > 0
    e2 = np.minimum(c2, size - c2)
    keep, inner = (np.minimum(*np.meshgrid(e2, e2)) > MARGIN + k for k in (0, 10))
    fine = repair(fine & keep, px, keep)
    big = np.repeat(np.repeat(target, 2, 0), 2, 1)
    lab, k = ndimage.label(big)
    lost = np.setdiff1d(np.arange(1, k + 1), lab[fine])   # a target without a mask shape keeps its own
    if len(lost):
        fine = repair(fine | (ndimage.binary_dilation(np.isin(lab, lost), iterations=3) & inner), px, keep)
    mask = contours(fine, px, 0.5 * px, 12.0, 1.5)
    tgt = contours(target, PX, 0.5 * PX, 24.0, 1.0)
    return name, mask, tgt, time.time() - t0


def test_tile():
    """Known violations: [(kind, loops)].  Radii, widths and spaces in nm; legal copies beside them."""
    def capsule(x0, y0, x1, y1, r, neck=None, n=160):
        t = np.linspace(-1, 1, n)
        half = np.full(n, r)
        if neck:
            half = r - (r - neck / 2) * np.exp(-(t / 0.16)**2)
        a = np.array([x0, y0]); d = np.array([x1 - x0, y1 - y0]); L = np.hypot(*d); d = d / L; m = np.array([-d[1], d[0]])
        s = (t + 1) / 2 * L
        up = a + s[:, None] * d + half[:, None] * m
        dn = a + s[:, None] * d - half[:, None] * m
        k = np.linspace(0, np.pi, 24)[1:-1]
        cap1 = a + L * d + r * (np.cos(k)[:, None] * m + np.sin(k)[:, None] * d)
        cap0 = a - r * (np.cos(k)[:, None] * m + np.sin(k)[:, None] * d)
        return np.vstack([up, cap1, dn[::-1], cap0])

    def ring(x, y, r, n=48):
        a = 2 * np.pi * np.arange(n) / n
        k = 3 / (2 + np.cos(2 * np.pi / n))          # a B-spline of points on a circle is smaller by this
        return np.stack([x + k * r * np.cos(a), y + k * r * np.sin(a)], 1)
    good = [capsule(500, 500, 1500, 500, 40, 34), capsule(500, 900, 1500, 900, 40), capsule(500, 1012, 1500, 1012, 40), ring(2500, 700, 40)]
    bad = [('width', [capsule(500, 2000, 1500, 2000, 40, 18)]),
           ('space', [capsule(500, 2500, 1500, 2500, 40), capsule(500, 2598, 1500, 2598, 40)]),
           ('area', [ring(2500, 2000, 14)]),
           ('hole', [ring(2500, 2900, 120), ring(2500, 2900, 13)[::-1]])]
    return good, bad, [('lost', [ring(3500, 2000, 60)])]


# ---------------------------------------------------------------------------- the carpet
def carpet(n):
    """n x n tile names (indices into the returned list); -1 empty."""
    names = list(TILES) + ['MRC_TEST']
    ix = {k: i for i, k in enumerate(names)}
    c = (np.arange(n) + 0.5) / n * 2 - 1
    x, y = np.meshgrid(c, c)
    ax, ay = np.abs(x), np.abs(y)
    e = 1 - np.maximum(ax, ay)                       # distance from the chip edge
    i, j = np.meshgrid(np.arange(n), np.arange(n))
    s = max(1, n // 250)                             # repeat of the small ornament, in tiles
    bi, bj = i // s, j // s
    m = np.full((n, n), ix['FILL'])
    # field: routing with scattered flowers
    m[:] = ix['ROUTING']
    m[(bi % 6 == 3) & (bj % 6 == 3)] = ix['ROSE']
    m[(bi % 6 == 0) & (bj % 6 == 0)] = ix['ISLIMI']
    m[(bi + bj) % 6 == 0] = np.where(((bi + bj) % 6 == 0) & (m == ix['ROUTING']), ix['WAVES'], m)[(bi + bj) % 6 == 0]
    # SRAM macros, four symmetric blocks with contact and strap frames
    for bx, by, bw, bh in ((0.56, 0.0, 0.10, 0.22), (0.0, 0.62, 0.24, 0.07)):
        d = np.maximum(np.abs(ax - bx) - bw, np.abs(ay - by) - bh)
        m[d < 0.012] = ix['STRAP']; m[d < 0.006] = ix['CONTACT']; m[d < 0] = ix['SRAM']
        m[(d < 0) & ((i // (4 * s)) % 8 == 0)] = ix['GRATING']
    # medallion (toranj) and its pendants
    r, t = np.hypot(x, y), np.arctan2(y, x)
    q = r / (1 + 0.07 * np.cos(16 * t))
    for lim, a, b in ((0.42, 'GIRIH8', 'KHATAM'), (0.36, 'SCALES', 'SCALES'), (0.30, 'SHAMSEH', 'GIRIH10'),
                      (0.20, 'CONTACT', 'VIA_ISO'), (0.15, 'ISLIMI', 'ROSE'), (0.07, 'SHAMSEH', 'SHAMSEH')):
        k = q < lim
        m[k] = np.where((np.floor(16 * (t / np.pi + 1)).astype(int) + (r * 40).astype(int)) % 2 == 0, ix[a], ix[b])[k]
    # corner pieces (lachak)
    rc, tc = np.hypot(0.80 - ax, 0.80 - ay), np.arctan2(0.80 - ay, 0.80 - ax)
    qc = rc / (1 + 0.08 * np.cos(12 * tc))
    k = (qc < 0.30) & (ax < 0.80) & (ay < 0.80)
    m[k] = np.where((rc * 30).astype(int) % 2 == 0, ix['GIRIH10'], ix['VIA_ISO'])[k]
    # borders (hashiyeh), with the pads in the outermost
    along = np.where(ax > ay, y, x)
    for lo, hi, a, b, p in ((0.17, 0.20, 'WAVES', 'GRATING', 60), (0.09, 0.17, 'GIRIH8', 'ROSE', 24),
                            (0.06, 0.09, 'ISO_LINE', 'KHATAM', 60), (0.02, 0.06, 'FILL', 'STRAP', 30)):
        k = (e >= lo) & (e < hi)
        m[k] = np.where(np.mod(along * p + 0.25, 2) < 1, ix[a], ix[b])[k]
    m[e < 0.02] = -1
    # monitor tiles with known violations
    for u, v in ((0.5, 0.965), (0.3, 0.035), (0.965, 0.5), (0.035, 0.7), (0.5, 0.3)):
        m[int(v * n), int(u * n)] = ix['MRC_TEST']
    return m, names


def frames(chip):
    """mm-long closed frames: [(outer, inner)] control points, 2 um wide."""
    out = []

    def add(f, length, w=2000.0):
        n = int(length / 10000.0)
        u = 2 * np.pi * np.arange(n) / n
        p, d = f(u), (f(u + 1e-6) - f(u - 1e-6)) / 2e-6
        nrm = np.stack([d[:, 1], -d[:, 0]], 1) / np.hypot(*d.T)[:, None]
        out.append((p + 0.5 * w * nrm, (p - 0.5 * w * nrm)[::-1]))
    c = chip / 2

    def square(a, k):                                # a rounded square, |x|^k + |y|^k = a^k
        def f(u):
            q = a / (np.abs(np.cos(u))**k + np.abs(np.sin(u))**k)**(1.0 / k)
            return np.stack([c + q * np.cos(u), c + q * np.sin(u)], 1)
        return f

    def flower(a, amp, k):
        def f(u):
            q = a * (1 + amp * np.cos(k * u))
            return np.stack([c + q * np.cos(u), c + q * np.sin(u)], 1)
        return f
    for a in (0.985, 0.94, 0.91, 0.83, 0.80):
        add(square(a * c, 40), 8 * c * a)
    add(flower(0.42 * c, 0.07, 16), 2 * np.pi * 0.42 * c * 1.4)
    add(flower(0.36 * c, 0.07, 16), 2 * np.pi * 0.36 * c * 1.4)
    add(flower(0.20 * c, 0.07, 16), 2 * np.pi * 0.20 * c * 1.4)
    add(flower(0.07 * c, 0.07, 16), 2 * np.pi * 0.07 * c * 1.4)
    return out


# ---------------------------------------------------------------------------- DXF
def spline(p, layer):
    """The uniform periodic cubic B-spline of the control points p (nm) as a clamped SPLINE (um)."""
    a, b, c = p[-1], p[0], p[1]
    n = len(p)
    # blossoms f(0,0,0), f(0,0,1), then the control points f(0,1,2), f(1,2,3), ..., f(n-1,n,n), f(n,n,n)
    end = (a + 4 * b + c) / 6
    q = np.vstack([end, (2 * b + c) / 3, p[1:], (a + 2 * b) / 3, end]) / 1000.0
    k = np.concatenate([[0, 0, 0], np.arange(n + 1), [n, n, n]])
    s = ['0\nSPLINE\n8\n%s\n70\n9\n71\n3\n72\n%d\n73\n%d' % (layer, len(k), len(q))]
    s.append('40\n' + '\n40\n'.join(map(str, k)))
    s.append('\n'.join('10\n%.6f\n20\n%.6f' % (u, v) for u, v in q))
    return '\n'.join(s) + '\n'


def inserts(m, names, pitch):
    """INSERT arrays that cover the map: runs along x, equal runs of successive rows joined."""
    out, open_ = [], {}
    for j in range(m.shape[0] + 1):
        now = {}
        if j < m.shape[0]:
            row = m[j]
            cut = np.concatenate([[0], np.flatnonzero(np.diff(row)) + 1, [len(row)]])
            for a, b in zip(cut[:-1], cut[1:]):
                if row[a] >= 0:
                    key = (int(a), int(b), int(row[a]))
                    now[key] = open_.pop(key, j)
        for (a, b, t), j0 in open_.items():
            out.append('0\nINSERT\n8\n0\n2\n%s\n10\n%.3f\n20\n%.3f\n70\n%d\n71\n%d\n44\n%.3f\n45\n%.3f\n' %
                       (names[t], a * pitch, j0 * pitch, b - a, j - j0, pitch, pitch))
        open_ = now
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('--chip-mm', type=float, default=10.0)
    ap.add_argument('--tile-um', type=float, default=5.0); ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--steps', type=int, default=40)
    a = ap.parse_args()
    t0 = time.time()
    size = a.tile_um * 1000.0
    n = int(round(a.chip_mm * 1000 / a.tile_um))
    with mp.Pool(a.jobs) as pool:
        tiles = pool.map(make_tile, [(k, size, a.steps) for k in TILES], chunksize=1)
    t1 = time.time()
    good, bad, lost = test_tile()
    tiles.append(('MRC_TEST', good + [l for _, ls in bad for l in ls], [l for _, ls in lost for l in ls], 0.0))
    m, names = carpet(n)
    rings = frames(a.chip_mm * 1e6)
    for ring in rings:                               # no tile within 2 um of a frame
        for p in ring:
            q = np.vstack([p + (np.roll(p, -1, 0) - p) * k / 8 for k in range(8)])
            for dx in (-2000, 0, 2000):
                for dy in (-2000, 0, 2000):
                    i, j = (np.floor((q + [dx, dy]) / size).astype(int)).T
                    k = (i >= 0) & (j >= 0) & (i < n) & (j < n)
                    m[j[k], i[k]] = -1
    count = {k: int(np.sum(m == i)) for i, k in enumerate(names)}
    ins = inserts(m, names, a.tile_um)
    info = {'chip_mm': a.chip_mm, 'tile_um': a.tile_um, 'tiles': count, 'placements': int(np.sum(m >= 0)), 'inserts': len(ins),
            'frames': len(rings), 'planted': {k: count['MRC_TEST'] for k, _ in bad + lost}, 'points': {}}
    with open(a.out + '.dxf', 'w') as f:
        f.write('0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n13\n0\nENDSEC\n0\nSECTION\n2\nBLOCKS\n')
        for name, mask, tgt, sec in tiles:
            f.write('0\nBLOCK\n8\n0\n2\n%s\n70\n0\n10\n0\n20\n0\n' % name)
            for p in mask:
                f.write(spline(p, 'MASK'))
            for p in tgt:
                f.write(spline(p, 'TARGET'))
            f.write('0\nENDBLK\n')
            info['points'][name] = [len(mask), sum(map(len, mask)), len(tgt), sum(map(len, tgt)), round(sec, 1)]
        f.write('0\nENDSEC\n0\nSECTION\n2\nENTITIES\n')
        for ring in rings:
            for p in ring:
                f.write(spline(p, 'MASK'))
        f.writelines(ins)
        f.write('0\nENDSEC\n0\nEOF\n')
    open(a.out + '.layermap', 'w').write('MASK 1 0\nTARGET 2 0\n')
    np.save(a.out + '.map.npy', m.astype(np.int8))
    json.dump(info, open(a.out + '.json', 'w'), indent=1)
    print('WAFERILT chip %.3g mm, %d placements of %d tiles in %d INSERTs, %d frames, ILT %.1f s, total %.1f s' %
          (a.chip_mm, info['placements'], sum(v > 0 for v in count.values()), len(ins), len(rings), t1 - t0, time.time() - t0))


if __name__ == '__main__':
    main()
