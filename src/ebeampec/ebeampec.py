#!/usr/bin/env python3
"""E-beam proximity-effect correction (PEC) for one layout layer: driver of `exec ebeampec`.

  ebeampec.py correct  --shapes S --out PREFIX [psf and solver options] [--backend cpu|gpu] [--host H]
  ebeampec.py calibrate --ref REF.npy --img IMG.npy --pixel H [--beta-scan b1,b2,...]   (cuPhoton)

Model (all lengths in um). Absorbed energy E(x) = sum_j D_j (box_j * psf)(x) with the normalised
multi-Gaussian point spread function

  psf(r) = sum_k w_k / (pi s_k^2) exp(-r^2 / s_k^2),   w = (1, eta, nu) / (1 + eta + nu),
  s = (alpha, beta, gamma)   (forward scattering, backscattering, optional mid-range term).

A uniformly exposed half-plane at dose 1 absorbs E = 1 deep inside and E = 1/2 on its edge, so the
default resist threshold is T = 1/2 and a dose of 1 is "correct" for a very large pad.

Box j seen from a point (x, y) through one Gaussian is exact and separable:
  I_k(box, x, y) = 1/4 [erf((x2-x)/s) - erf((x1-x)/s)] [erf((y2-y)/s) - erf((y1-y)/s)].

Each box gets one control point: the midpoint of its longest edge that lies on the true pattern
boundary (boxes from a healed MAGPARSER layer abut, so shared edges are not boundaries), target
energy T; a box with no boundary edge gets its centre, target 2T (interior of a large pad).
PEC solves the linear system  A D = t,  A_ij = energy at control point i from box j at unit dose:

  * Gaussians with s < near_factor * h (forward scattering): exact erf, sparse, cut off at 6 s;
  * the others (backscattering): dose-weighted area coverage rasterised on a grid of pitch h
    (exact pixel fractions), convolved by FFT with the pixel-integrated Gaussian (exact erf
    differences), sampled bilinearly at the control points. Error O((h/s)^2).

The operator is applied matrix-free (sparse forward part + rasterise/FFT/sample) and solved with
GMRES, on the CPU (NumPy/SciPy, pocketfft threads) or on a CUDA GPU (CuPy: cuSPARSE, cuFFT,
cupyx GMRES). With --host the job is shipped over ssh (scp in, run, scp out) to a GPU machine.

cuPhoton (NVIDIA, PyPI `cuphoton`) is used where its model is the PEC model: the proximity PSF is
a sum of Gaussians, which is exactly cuPhoton.xpois's Gaussian-basis convolution kernel. The
`calibrate` command fits the PSF weights (and so eta) to an exposure image of a known pattern with
cuphoton.xpois.solve_constant_kernel (GPU normal equations when CuPy is present) and scans beta.
The correction itself does not call cuPhoton: it has no public convolution or linear-solver API
for this; it uses CuPy's cuFFT/cuSPARSE directly (cuPhoton uses the same cupyx FFT internally).

Outputs of `correct` (PREFIX.*):
  .dose    one line per input shape: index dose dose_class energy_before energy_after kind
  .report  key=value lines (EBEAMPEC ...) read back by MAGPARSER
  _dose.oas / .gds  (when gdstk is importable locally) the shapes with datatype = dose class and
           GDS property 1 = dose, the usual hand-off format to e-beam data preparation.
"""
import argparse, math, os, shlex, subprocess, sys, time

import numpy as np

SQRT_PI = math.sqrt(math.pi)


# ------------------------------------------------------------------------------------------ backend
class Backend:
    def __init__(self, name):
        self.name = name
        if name == 'gpu':
            import cupy as cp
            import cupyx.scipy.sparse as csp
            import cupyx.scipy.sparse.linalg as cspl
            from cupyx.scipy.special import erf as cerf
            self.xp, self.sp, self.spl, self.erf = cp, csp, cspl, cerf
            self.fft = cp.fft
            self.device = cp.cuda.runtime.getDeviceProperties(0)['name'].decode()
        else:
            import scipy.sparse as ssp
            import scipy.sparse.linalg as sspl
            import scipy.fft as sfft
            from scipy.special import erf as serf
            self.xp, self.sp, self.spl, self.erf = np, ssp, sspl, serf
            self.fft = sfft
            self.device = 'cpu'

    def asarray(self, a):
        return self.xp.asarray(a)

    def tonp(self, a):
        return a.get() if self.name == 'gpu' else np.asarray(a)

    def csr(self, m):
        """scipy CSR -> backend CSR"""
        if self.name == 'gpu':
            return self.sp.csr_matrix(m)
        return m.tocsr()

    def rfft2(self, a, shape):
        if self.name == 'gpu':
            return self.fft.rfft2(a, s=shape)
        return self.fft.rfft2(a, s=shape, workers=-1)

    def irfft2(self, a, shape):
        if self.name == 'gpu':
            return self.fft.irfft2(a, s=shape)
        return self.fft.irfft2(a, s=shape, workers=-1)

    def sync(self):
        if self.name == 'gpu':
            self.xp.cuda.Device().synchronize()


# ------------------------------------------------------------------------------------------ PSF
def psf_terms(alpha, beta, eta, gamma=0.0, nu=0.0):
    s = [alpha, beta] + ([gamma] if nu > 0 and gamma > 0 else [])
    w = [1.0, eta] + ([nu] if nu > 0 and gamma > 0 else [])
    tot = sum(w)
    return [(si, wi / tot) for si, wi in zip(s, w)]


def box_gauss(erf, x1, y1, x2, y2, x, y, s):
    """energy at (x, y) from a unit-dose box through the unit-integral Gaussian exp(-r^2/s^2)/(pi s^2)"""
    return 0.25 * (erf((x2 - x) / s) - erf((x1 - x) / s)) * (erf((y2 - y) / s) - erf((y1 - y) / s))


# ------------------------------------------------------------------------------------------ geometry
class BoxIndex:
    """point -> boxes (expanded by `pad`) queries through a Sort-Tile-Recursive R-tree
    (shapely.STRtree, bulk query in C); works for any mix of box sizes and aspect ratios"""

    def __init__(self, B, cell, pad):
        import shapely
        self.B, self.pad = B, pad
        self.shapely = shapely
        self.tree = shapely.STRtree(shapely.box(B[:, 0] - pad, B[:, 1] - pad, B[:, 2] + pad, B[:, 3] + pad))

    def candidates(self, px, py):
        """(point index, box index) pairs whose expanded box contains the point"""
        pi, bi = self.tree.query(self.shapely.points(px, py), predicate='intersects')
        return pi.astype(np.int64), bi.astype(np.int64)


def control_points(B, index):
    """midpoint of the longest boundary edge of each box (kind 1), else the centre (kind 0)"""
    n = len(B)
    w, h = B[:, 2] - B[:, 0], B[:, 3] - B[:, 1]
    eps = 1e-6 * np.maximum(np.maximum(w, h), 1e-3)
    xm, ym = 0.5 * (B[:, 0] + B[:, 2]), 0.5 * (B[:, 1] + B[:, 3])
    # edges: left, right, bottom, top -> (probe point just outside, point on edge, length)
    probes = [(B[:, 0] - eps, ym, B[:, 0], ym, h), (B[:, 2] + eps, ym, B[:, 2], ym, h),
              (xm, B[:, 1] - eps, xm, B[:, 1], w), (xm, B[:, 3] + eps, xm, B[:, 3], w)]
    best_len = np.full(n, -1.0)
    cx, cy, kind = xm.copy(), ym.copy(), np.zeros(n, np.int8)
    for (qx, qy, ex, ey, L) in probes:
        pi, bi = index.candidates(qx, qy)
        inside = (qx[pi] > B[bi, 0]) & (qx[pi] < B[bi, 2]) & (qy[pi] > B[bi, 1]) & (qy[pi] < B[bi, 3])
        covered = np.zeros(n, bool)
        covered[pi[inside]] = True
        take = (~covered) & (L > best_len)
        best_len[take] = L[take]
        cx[take], cy[take], kind[take] = ex[take], ey[take], 1
    return cx, cy, kind


def near_matrix(B, cx, cy, terms, index, erf=None):
    """sparse (ctrl x box) energy matrix of the given (small) Gaussian terms, exact erf, cutoff 6 s"""
    import scipy.sparse as ssp
    from scipy.special import erf as serf
    n = len(B)
    if not terms:
        return ssp.csr_matrix((n, n))
    pi, bi = index.candidates(cx, cy)
    val = np.zeros(pi.size)
    for s, w in terms:
        val += w * box_gauss(serf, B[bi, 0], B[bi, 1], B[bi, 2], B[bi, 3], cx[pi], cy[pi], s)
    keep = val > 0
    return ssp.csr_matrix((val[keep], (pi[keep], bi[keep])), shape=(n, n))


class GridOperator:
    """backscatter part: rasterise dose-weighted coverage (R), FFT-convolve, sample at control
    points (P). Grid pitch h, origin x0/y0, pad of 4 s_max on each side."""

    def __init__(self, be, B, cx, cy, terms, h):
        import scipy.sparse as ssp
        from scipy.special import erf as serf
        self.be, self.h = be, h
        smax = max(s for s, _ in terms)
        pad = 4.0 * smax
        self.x0 = B[:, 0].min() - pad
        self.y0 = B[:, 1].min() - pad
        nx = int(math.ceil((B[:, 2].max() + pad - self.x0) / h)) + 1
        ny = int(math.ceil((B[:, 3].max() + pad - self.y0) / h)) + 1
        self.nx, self.ny = nx, ny
        # R: pixel coverage fractions. Split small boxes (explicit sparse entries) from large
        # interior boxes (exact 2D difference-array + prefix-sum for interior pixels, O(1)/box
        # instead of O(W*H/h^2) CSR explosion on large pads/power planes).
        ix1 = np.floor((B[:, 0] - self.x0) / h).astype(np.int64)
        ix2 = np.floor((B[:, 2] - self.x0) / h - 1e-12).astype(np.int64)
        iy1 = np.floor((B[:, 1] - self.y0) / h).astype(np.int64)
        iy2 = np.floor((B[:, 3] - self.y0) / h - 1e-12).astype(np.int64)
        cx_, cy_ = ix2 - ix1 + 1, iy2 - iy1 + 1
        tot = cx_ * cy_
        big = (cx_ >= 4) & (cy_ >= 4) & (tot > 64)
        small_idx = np.nonzero(~big)[0]
        big_idx = np.nonzero(big)[0]
        # 1) Small boxes: exact per-pixel coverage in sparse CSR
        row_parts, col_parts, val_parts = [], [], []
        if small_idx.size > 0:
            t_s = tot[small_idx]
            cols = np.repeat(small_idx, t_s)
            l = np.arange(t_s.sum()) - np.repeat(np.cumsum(t_s) - t_s, t_s)
            ix = ix1[cols] + l % cx_[cols]
            iy = iy1[cols] + l // cx_[cols]
            fx = (np.minimum(self.x0 + (ix + 1) * h, B[cols, 2]) - np.maximum(self.x0 + ix * h, B[cols, 0])) / h
            fy = (np.minimum(self.y0 + (iy + 1) * h, B[cols, 3]) - np.maximum(self.y0 + iy * h, B[cols, 1])) / h
            row_parts.append(iy * nx + ix)
            col_parts.append(cols)
            val_parts.append(np.clip(fx, 0, 1) * np.clip(fy, 0, 1))
        # 2) Large boxes: perimeter pixels in CSR + 2D difference array for full-coverage interior
        self.big_idx = big_idx
        if big_idx.size > 0:
            # Perimeter: top & bottom rows (full width cx_) + left & right cols (inner height cy_-2)
            for bi in big_idx:
                x1i, x2i, y1i, y2i = int(ix1[bi]), int(ix2[bi]), int(iy1[bi]), int(iy2[bi])
                xs_tb = np.arange(x1i, x2i + 1, dtype=np.int64)
                fx_tb = np.clip((np.minimum(self.x0 + (xs_tb + 1) * h, B[bi, 2]) -
                                 np.maximum(self.x0 + xs_tb * h, B[bi, 0])) / h, 0.0, 1.0)
                fy_b = float(np.clip((min(self.y0 + (y1i + 1) * h, B[bi, 3]) - max(self.y0 + y1i * h, B[bi, 1])) / h, 0.0, 1.0))
                fy_t = float(np.clip((min(self.y0 + (y2i + 1) * h, B[bi, 3]) - max(self.y0 + y2i * h, B[bi, 1])) / h, 0.0, 1.0))
                ys_lr = np.arange(y1i + 1, y2i, dtype=np.int64)
                fy_lr = np.clip((np.minimum(self.y0 + (ys_lr + 1) * h, B[bi, 3]) -
                                 np.maximum(self.y0 + ys_lr * h, B[bi, 1])) / h, 0.0, 1.0)
                fx_l = float(np.clip((min(self.x0 + (x1i + 1) * h, B[bi, 2]) - max(self.x0 + x1i * h, B[bi, 0])) / h, 0.0, 1.0))
                fx_r = float(np.clip((min(self.x0 + (x2i + 1) * h, B[bi, 2]) - max(self.x0 + x2i * h, B[bi, 0])) / h, 0.0, 1.0))
                r_p = np.concatenate([y1i * nx + xs_tb, y2i * nx + xs_tb, ys_lr * nx + x1i, ys_lr * nx + x2i])
                v_p = np.concatenate([fx_tb * fy_b, fx_tb * fy_t, fy_lr * fx_l, fy_lr * fx_r])
                row_parts.append(r_p)
                col_parts.append(np.full(r_p.size, bi, dtype=np.int64))
                val_parts.append(v_p)
            # 2D difference-array sparse matrix D_diff: 4 entries per big box; cumsum(cumsum(diff, 0), 1)
            bx1 = ix1[big_idx] + 1; bx2 = ix2[big_idx]     # interior [bx1, bx2)
            by1 = iy1[big_idx] + 1; by2 = iy2[big_idx]     # interior [by1, by2)
            dr = np.concatenate([by1 * (nx + 1) + bx1, by1 * (nx + 1) + bx2,
                                 by2 * (nx + 1) + bx1, by2 * (nx + 1) + bx2])
            dc = np.tile(big_idx, 4)
            dv = np.concatenate([np.ones(big_idx.size), -np.ones(big_idx.size),
                                 -np.ones(big_idx.size), np.ones(big_idx.size)])
            self.R_diff = be.csr(ssp.csr_matrix((dv, (dr, dc)), shape=((ny + 1) * (nx + 1), len(B))))
        else:
            self.R_diff = None
        if row_parts:
            rows = np.concatenate(row_parts)
            cols = np.concatenate(col_parts)
            vals = np.concatenate(val_parts)
        else:
            rows = np.empty(0, np.int64); cols = np.empty(0, np.int64); vals = np.empty(0, np.float64)
        self.R = be.csr(ssp.csr_matrix((vals, (rows, cols)), shape=(nx * ny, len(B))))
        self.nnz_R = vals.size + (4 * big_idx.size)
        # P: bilinear sampling of pixel-centre values (centre of pixel i at x0 + (i + 1/2) h)
        fx = (cx - self.x0) / h - 0.5
        fy = (cy - self.y0) / h - 0.5
        ix = np.clip(np.floor(fx).astype(np.int64), 0, nx - 2)
        iy = np.clip(np.floor(fy).astype(np.int64), 0, ny - 2)
        tx, ty = fx - ix, fy - iy
        n = len(cx)
        prow = np.repeat(np.arange(n), 4)
        pcol = np.stack([iy * nx + ix, iy * nx + ix + 1, (iy + 1) * nx + ix, (iy + 1) * nx + ix + 1], 1).ravel()
        pval = np.stack([(1 - tx) * (1 - ty), tx * (1 - ty), (1 - tx) * ty, tx * ty], 1).ravel()
        self.P = be.csr(ssp.csr_matrix((pval, (prow, pcol)), shape=(n, nx * ny)))
        # kernel: energy at a pixel centre from a fully covered pixel at offset (i, j), exact
        r = int(math.ceil(pad / h)) + 1
        self.r = r
        k = np.arange(-r, r + 1) * h
        K = np.zeros((2 * r + 1, 2 * r + 1))
        for s, w in terms:
            g = 0.5 * (serf((k + 0.5 * h) / s) - serf((k - 0.5 * h) / s))
            K += w * np.outer(g, g)
        self.kernel_sum = K.sum()
        from scipy.fft import next_fast_len
        self.shape = (next_fast_len(ny + 2 * r, real=True), next_fast_len(nx + 2 * r, real=True))
        Kp = np.zeros(self.shape)
        Kp[:2 * r + 1, :2 * r + 1] = K
        Kp = np.roll(Kp, (-r, -r), axis=(0, 1))          # centre the kernel at (0, 0)
        self.Kf = be.rfft2(be.asarray(Kp), self.shape)

    def apply(self, d):
        be, xp = self.be, self.be.xp
        img = (self.R @ d).reshape(self.ny, self.nx)
        if self.R_diff is not None:
            diff = (self.R_diff @ d).reshape(self.ny + 1, self.nx + 1)
            img = img + xp.cumsum(xp.cumsum(diff, axis=0), axis=1)[:self.ny, :self.nx]
        F = be.rfft2(img, self.shape)
        out = be.irfft2(F * self.Kf, self.shape)[:self.ny, :self.nx]
        return self.P @ out.ravel()


class PecOperator:
    def __init__(self, be, B, terms, h, near_factor=3.0, exact=False):
        t0 = time.perf_counter()
        self.be, self.B = be, B
        near = [(s, w) for s, w in terms if exact or s < near_factor * h]
        far = [(s, w) for s, w in terms if not (exact or s < near_factor * h)]
        self.near_terms, self.far_terms = near, far
        cut = 6.0 * max([s for s, _ in near], default=0.0)
        diag = np.hypot(B[:, 2] - B[:, 0], B[:, 3] - B[:, 1])
        cell = max(cut, float(np.median(diag)) if len(B) else 1.0, 1e-3)
        index = BoxIndex(B, cell, max(cut, 1e-6))
        self.cx, self.cy, self.kind = control_points(B, index)
        Nh = near_matrix(B, self.cx, self.cy, near, index)
        self.N = be.csr(Nh)
        self.G = GridOperator(be, B, self.cx, self.cy, far, h) if far else None
        self.n = len(B)
        # Jacobi preconditioner: exact near diagonal + a rough backscatter self term
        self.diag = be.asarray(np.asarray(Nh.diagonal()).ravel() + 0.5 * sum(w for _, w in far))
        self.setup_seconds = time.perf_counter() - t0
        self.nmatvec = 0

    def matvec(self, d):
        self.nmatvec += 1
        y = self.N @ d
        if self.G is not None:
            y = y + self.G.apply(d)
        return y


def solve_pec(op, target, tol=1e-10, maxiter=400):
    be = op.be
    xp, spl = be.xp, be.spl
    n = op.n
    A = spl.LinearOperator((n, n), matvec=op.matvec, dtype=np.float64)
    M = spl.LinearOperator((n, n), matvec=lambda v: v / op.diag, dtype=np.float64)
    t = be.asarray(target)
    x0 = t / op.diag
    count = [0]

    def cb(_):
        count[0] += 1
    import inspect
    # cupyx GMRES tests convergence only at the end of a restart cycle: short cycles on the GPU
    kw = dict(x0=x0, M=M, restart=40 if be.name == 'cpu' else 8, maxiter=maxiter, callback=cb, atol=0.0)
    params = inspect.signature(spl.gmres).parameters
    kw['rtol' if 'rtol' in params else 'tol'] = tol
    if 'callback_type' in params and be.name == 'cpu':
        kw['callback_type'] = 'pr_norm'
    m0 = op.nmatvec
    d, info = spl.gmres(A, t, **kw)
    return d, info, op.nmatvec - m0


def quantize(d, nclass, dmin, dmax):
    """logarithmic dose classes between dmin and dmax (class 0 .. nclass-1)"""
    if nclass <= 0 or dmax <= dmin:
        return np.zeros(d.size, np.int32), d.copy()
    ld = np.log(d.clip(dmin, dmax))
    c = np.rint((ld - math.log(dmin)) / (math.log(dmax) - math.log(dmin)) * (nclass - 1)).astype(np.int32)
    q = np.exp(math.log(dmin) + c * (math.log(dmax) - math.log(dmin)) / (nclass - 1))
    return c, q


# ------------------------------------------------------------------------------------------ correct
def read_shapes(path, binary=False):
    if binary or path.endswith('.bin'):
        raw = np.fromfile(path, dtype='<f8')
        if raw.size % 4 != 0:
            raise SystemExit('ebeampec: %s: binary shape table size not a multiple of 4 float64s' % path)
        B = raw.reshape(-1, 4).astype(np.float64, copy=False)
    else:
        B = np.loadtxt(path, comments='#', ndmin=2)
        if B.shape[1] < 4:
            raise SystemExit('ebeampec: %s: need x1 y1 x2 y2 per line' % path)
        B = B[:, :4].astype(np.float64)
    bad = (B[:, 2] <= B[:, 0]) | (B[:, 3] <= B[:, 1])
    if bad.any():
        raise SystemExit('ebeampec: %d degenerate boxes' % bad.sum())
    return B


def run_correct(a, B=None, quiet=False):
    t_all = time.perf_counter()
    be = Backend(a.backend)
    if B is None:
        B = read_shapes(a.shapes, binary=getattr(a, 'shapes_bin', False))
    terms = psf_terms(a.alpha, a.beta, a.eta, a.gamma, a.nu)
    h = a.grid if a.grid > 0 else a.beta / 10.0
    op = PecOperator(be, B, terms, h, a.near_factor, a.exact)
    T = a.thresh
    target = np.where(op.kind == 1, T, a.interior * T)
    one = be.asarray(np.ones(op.n))
    be.sync(); t0 = time.perf_counter()
    e_before = be.tonp(op.matvec(one))
    if a.no_correct:
        d = np.ones(op.n); info, iters = 0, 0
    else:
        d, info, iters = solve_pec(op, target, a.tol, a.maxiter)
        d = be.tonp(d)
    be.sync(); t_solve = time.perf_counter() - t0
    e_after = be.tonp(op.matvec(be.asarray(d)))
    dmin = a.dmin if a.dmin > 0 else max(d.min(), 1e-3)
    dmax = a.dmax if a.dmax > 0 else d.max()
    cls, dq = quantize(d, a.classes, dmin, dmax)
    e_q = be.tonp(op.matvec(be.asarray(dq))) if a.classes > 0 else e_after
    # edge slope of the forward term for the CD estimate: dE/dx = D sum_near w / (s sqrt(pi))
    slope_unit = sum(w / (s * SQRT_PI) for s, w in terms if s < 3 * h or a.exact) or \
        sum(w / (s * SQRT_PI) for s, w in terms)
    edge = op.kind == 1

    def stats(e, dose):
        if not edge.any():
            return dict(emin=float('nan'), emax=float('nan'), erms=float('nan'), cd_nm=float('nan'))
        r = (e[edge] - T) / T
        dx = (e[edge] - T) / (dose[edge] * slope_unit)        # edge displacement, um (+ = outwards)
        return dict(emin=float(e[edge].min()), emax=float(e[edge].max()), erms=float(np.sqrt(np.mean(r * r))),
                    rmax=float(np.abs(r).max()), cd_nm=float(2000.0 * np.abs(dx).max()))
    sb, sa, sq = stats(e_before, np.ones(op.n)), stats(e_after, d), stats(e_q, dq)
    resid = float(np.abs(e_after - target).max() / T)
    rep = dict(backend=be.name, device=be.device.replace(' ', '_'), shapes=op.n, edge_ctrl=int(edge.sum()),
               interior_ctrl=int((~edge).sum()), h_um=h, near_terms=len(op.near_terms), grid_terms=len(op.far_terms),
               grid='%dx%d' % (op.G.nx, op.G.ny) if op.G else '0x0', nnz_near=int(op.N.nnz),
               gmres_info=int(info), matvecs=iters, resid=resid,
               dose_min=float(d.min()), dose_max=float(d.max()), dose_mean=float(d.mean()),
               before_edge_min=sb['emin'], before_edge_max=sb['emax'], before_edge_rms=sb['erms'],
               before_cd_err_nm=sb['cd_nm'], after_edge_min=sa['emin'], after_edge_max=sa['emax'],
               after_edge_rms=sa['erms'], after_cd_err_nm=sa['cd_nm'], classes=a.classes,
               quant_edge_rms=sq['erms'], quant_cd_err_nm=sq['cd_nm'],
               setup_s=op.setup_seconds, solve_s=t_solve, total_s=time.perf_counter() - t_all)
    if a.out:
        with open(a.out + '.dose', 'w') as f:
            f.write('# index dose class energy_before energy_after kind(1=edge,0=interior)\n')
            for i in range(op.n):
                f.write('%d %.10e %d %.10e %.10e %d\n' % (i + 1, d[i], cls[i], e_before[i], e_after[i], op.kind[i]))
        with open(a.out + '.report', 'w') as f:
            f.write('EBEAMPEC psf alpha_um=%g beta_um=%g eta=%g gamma_um=%g nu=%g thresh=%g\n'
                    % (a.alpha, a.beta, a.eta, a.gamma, a.nu, T))
            f.write('EBEAMPEC ' + ' '.join('%s=%s' % (k, fmt(v)) for k, v in rep.items()) + '\n')
    if not quiet:
        print('EBEAMPEC ' + ' '.join('%s=%s' % (k, fmt(v)) for k, v in rep.items()))
    return rep, d, e_before, e_after, op


def fmt(v):
    if isinstance(v, float):
        return '%.9e' % v
    return str(v)


def write_layout(B, d, cls, out, layer, unit_um, nclass=0):
    try:
        import gdstk
    except ImportError:
        return None
    lib = gdstk.Library(unit=1e-6, precision=unit_um * 1e-6)
    top = lib.new_cell('EBEAMPEC')
    if nclass > 0:
        # Compact dose-LUT mode: datatype = class, property 1 holds quantized class dose
        # (so OASIS property repetition compresses repeated class strings to ~0 B/box).
        class_dose = {}
        for di, ci in zip(d, cls):
            c = int(ci)
            if c not in class_dose:
                class_dose[c] = []
            class_dose[c].append(float(di))
        lut = {c: '%.6f' % (sum(v) / len(v)) for c, v in class_dose.items()}
        for (x1, y1, x2, y2), ci in zip(B, cls):
            c = int(ci)
            r = gdstk.rectangle((x1, y1), (x2, y2), layer=layer, datatype=c)
            r.set_gds_property(1, lut[c])
            top.add(r)
    else:
        for (x1, y1, x2, y2), di, ci in zip(B, d, cls):
            r = gdstk.rectangle((x1, y1), (x2, y2), layer=layer, datatype=int(ci))
            r.set_gds_property(1, '%.6f' % di)
            top.add(r)
    path = out + '_dose.oas'
    lib.write_oas(path)
    return path


# ------------------------------------------------------------------------------------------ remote
def run_remote(a):
    """scp the shape file and this driver to HOST, run there with --backend (default gpu), fetch
    PREFIX.dose/.report back"""
    host = a.host
    tag = 'ebeampec_%d_%d' % (os.getpid(), int(time.time()))
    rdir = '/tmp/' + tag
    py = a.remote_python
    ssh = ['ssh', '-o', 'BatchMode=yes', host]
    subprocess.run(ssh + ['mkdir', '-p', rdir], check=True)
    subprocess.run(['scp', '-q', '-o', 'BatchMode=yes', os.path.abspath(__file__), a.shapes,
                    '%s:%s/' % (host, rdir)], check=True)
    args = [py, rdir + '/ebeampec.py', 'correct', '--shapes', rdir + '/' + os.path.basename(a.shapes),
            '--out', rdir + '/r', '--backend', a.backend]
    if getattr(a, 'shapes_bin', False):
        args.append('--shapes-bin')
    for k in ('alpha', 'beta', 'eta', 'gamma', 'nu', 'thresh', 'interior', 'grid', 'near_factor', 'tol', 'maxiter',
              'classes', 'dmin', 'dmax'):
        args += ['--' + k.replace('_', '-'), repr(getattr(a, k))]
    if a.exact:
        args.append('--exact')
    if a.no_correct:
        args.append('--no-correct')
    t0 = time.perf_counter()
    def q(x):                                  # quote, but keep ~/ expanding on the remote side
        return '"$HOME"/' + shlex.quote(x[2:]) if x.startswith('~/') else shlex.quote(x)
    r = subprocess.run(ssh + [' '.join(q(x) for x in args)], capture_output=True, text=True)
    if r.returncode != 0:
        sys.stderr.write(r.stdout + r.stderr)
        subprocess.run(ssh + ['rm', '-rf', rdir], check=False)
        raise SystemExit('ebeampec: remote run on %s failed' % host)
    subprocess.run(['scp', '-q', '-o', 'BatchMode=yes', '%s:%s/r.dose' % (host, rdir), a.out + '.dose'], check=True)
    subprocess.run(['scp', '-q', '-o', 'BatchMode=yes', '%s:%s/r.report' % (host, rdir), a.out + '.report'],
                   check=True)
    subprocess.run(ssh + ['rm', '-rf', rdir], check=False)
    with open(a.out + '.report', 'a') as f:
        f.write('EBEAMPEC remote host=%s wall_s=%.3f\n' % (host, time.perf_counter() - t0))
    sys.stdout.write(r.stdout)


# ------------------------------------------------------------------------------------------ calibrate
def run_calibrate(ref, img, pixel, alpha, betas, kernel_half=None, backend='auto'):
    """Fit psf weights to an exposure image with cuPhoton's Gaussian-basis kernel solver.

    ref: written pattern (dose x coverage) image, img: absorbed-energy image, same grid (pitch
    `pixel` um). For a trial beta the basis is {G(alpha), G(beta)} (cuPhoton sigma = s/sqrt2 in
    pixels, polynomial degree 0, i.e. exactly the double-Gaussian PSF); the fitted coefficients
    give the energy fractions, eta = a_beta S_beta / (a_alpha S_alpha). beta minimises chi2: a
    coarse scan over `betas`, a fine scan around the best point, a parabola through the three
    best fine points, and a last fit at the parabola's vertex."""
    from cuphoton.xpois import GaussianBasisComponent, solve_constant_kernel

    def fit(b):
        half = kernel_half or int(math.ceil(4.0 * max(betas) / pixel))
        ks = (2 * half + 1, 2 * half + 1)
        comps = [GaussianBasisComponent(sigma=max(alpha / math.sqrt(2) / pixel, 0.15), degree=0),
                 GaussianBasisComponent(sigma=b / math.sqrt(2) / pixel, degree=0)]
        res = solve_constant_kernel(ref, img, comps, kernel_shape=ks, background_degree=0, backend=backend)
        S = res.basis_kernels.reshape(len(comps), -1).sum(1)
        frac = res.kernel_coefficients * S
        return (float(b), float(res.chi2), float(frac[1] / frac[0]), float(frac.sum()), res.backend)

    coarse = [fit(b) for b in betas]
    k = int(np.argmin([r[1] for r in coarse]))
    lo = coarse[max(k - 1, 0)][0]
    hi = coarse[min(k + 1, len(coarse) - 1)][0]
    fine = [fit(b) for b in np.linspace(lo, hi, 9)]
    bs = np.array([r[0] for r in fine]); c2 = np.array([r[1] for r in fine])
    k = int(np.clip(np.argmin(c2), 1, len(bs) - 2))
    x, y = bs[k - 1:k + 2], c2[k - 1:k + 2]
    den = (x[0] - x[1]) * (x[0] - x[2]) * (x[1] - x[2])
    A = (x[2] * (y[1] - y[0]) + x[1] * (y[0] - y[2]) + x[0] * (y[2] - y[1])) / den
    Bc = (x[2] ** 2 * (y[0] - y[1]) + x[1] ** 2 * (y[2] - y[0]) + x[0] ** 2 * (y[1] - y[2])) / den
    beta_fit = float(-Bc / (2 * A)) if A > 0 else float(x[1])
    last = fit(beta_fit)
    return dict(beta=beta_fit, eta=last[2], chi2=last[1], energy=last[3], scan=coarse + fine + [last],
                backend=last[4], fits=len(coarse) + len(fine) + 1)


def synth_exposure(shape, pixel, alpha, beta, eta, seed=1, density=0.02, noise=0.0):
    """random dots/bars calibration pattern and its exact-on-grid exposure (FFT, pixel-integrated)"""
    from scipy.special import erf
    from scipy.signal import fftconvolve
    rng = np.random.default_rng(seed)
    ref = (rng.random(shape) < density).astype(np.float64)
    ny, nx = shape
    ref[ny // 4:ny // 4 + 6, nx // 5:4 * nx // 5] = 1.0         # a bar and a pad: long-range content
    ref[ny // 2:ny // 2 + ny // 6, nx // 2:nx // 2 + nx // 6] = 1.0
    out = np.zeros(shape)
    for s, w in psf_terms(alpha, beta, eta):
        r = int(math.ceil(4 * s / pixel)) + 1
        k = np.arange(-r, r + 1) * pixel
        g = 0.5 * (erf((k + 0.5 * pixel) / s) - erf((k - 0.5 * pixel) / s))
        out += w * fftconvolve(ref, np.outer(g, g), mode='same')
    if noise > 0:
        out += noise * rng.standard_normal(shape)
    return ref, out


# ------------------------------------------------------------------------------------------ CLI
def add_psf_args(p):
    p.add_argument('--alpha', type=float, default=0.03, help='forward scattering range, um')
    p.add_argument('--beta', type=float, default=30.0, help='backscattering range, um')
    p.add_argument('--eta', type=float, default=0.7, help='backscatter / forward energy ratio')
    p.add_argument('--gamma', type=float, default=0.0, help='optional third Gaussian range, um')
    p.add_argument('--nu', type=float, default=0.0, help='optional third Gaussian weight (relative to forward)')
    p.add_argument('--thresh', type=float, default=0.5, help='resist threshold, in half-plane units')
    p.add_argument('--interior', type=float, default=2.0, help='target factor for boxes with no boundary edge')
    p.add_argument('--grid', type=float, default=0.0, help='backscatter grid pitch um (default beta/10)')
    p.add_argument('--near-factor', type=float, default=3.0, help='Gaussians with s < near_factor*h are exact')
    p.add_argument('--exact', action='store_true', help='all Gaussians exact erf (small patterns only)')
    p.add_argument('--tol', type=float, default=1e-10)
    p.add_argument('--maxiter', type=int, default=400)
    p.add_argument('--classes', type=int, default=0, help='number of logarithmic dose classes (0 = none)')
    p.add_argument('--dmin', type=float, default=0.0)
    p.add_argument('--dmax', type=float, default=0.0)
    p.add_argument('--no-correct', action='store_true', help='only evaluate the uniform-dose exposure')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('correct')
    c.add_argument('--shapes', required=True)
    c.add_argument('--shapes-bin', action='store_true', help='shapes file is raw little-endian float64[N,4]')
    c.add_argument('--out', required=True)
    c.add_argument('--backend', default='cpu', choices=['cpu', 'gpu'])
    c.add_argument('--host', default='', help='run on this ssh host (shapes and driver are copied)')
    c.add_argument('--remote-python', default='~/venv_cuphoton/bin/python')
    c.add_argument('--layer', type=int, default=0, help='layer number for the dose-annotated layout')
    c.add_argument('--unit-um', type=float, default=0.001)
    c.add_argument('--no-layout', action='store_true', help='do not write PREFIX_dose.oas')
    add_psf_args(c)
    k = sub.add_parser('calibrate')
    k.add_argument('--ref', required=True); k.add_argument('--img', required=True)
    k.add_argument('--pixel', type=float, required=True)
    k.add_argument('--alpha', type=float, default=0.03)
    k.add_argument('--beta-scan', default='')
    k.add_argument('--backend', default='auto')
    a = ap.parse_args(argv)
    if a.cmd == 'correct':
        if a.host:
            run_remote(a)
        else:
            run_correct(a)
        # dose-annotated layout, written where the shapes are (needs gdstk)
        try:
            if a.no_layout:
                return
            dd = np.loadtxt(a.out + '.dose', comments='#', ndmin=2)
            p = write_layout(read_shapes(a.shapes, binary=a.shapes_bin), dd[:, 1], dd[:, 2].astype(int),
                             a.out, a.layer, a.unit_um, nclass=a.classes)
            if p:
                with open(a.out + '.report', 'a') as f:
                    f.write('EBEAMPEC layout=%s\n' % p)
        except Exception as e:                                 # layout is optional
            sys.stderr.write('ebeampec: no dose layout (%s)\n' % e)
    elif a.cmd == 'calibrate':
        ref, img = np.load(a.ref), np.load(a.img)
        betas = [float(x) for x in a.beta_scan.split(',')] if a.beta_scan else \
            list(np.geomspace(2 * a.pixel, 60 * a.pixel, 12))
        r = run_calibrate(ref, img, a.pixel, a.alpha, betas, backend=a.backend)
        print('EBEAMPEC calibrate beta_um=%.6g eta=%.6g backend=%s' % (r['beta'], r['eta'], r['backend']))


if __name__ == '__main__':
    main()
