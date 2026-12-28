#!/usr/bin/env python3
"""db_multibeam_writer tiled=1: the written doses are simulated again here (scipy) from the shots CSV.
  tiled_check.py WRITER WORKDIR     exit status = number of failed checks"""
import os, struct, subprocess, sys
import numpy as np
from scipy.ndimage import convolve1d
from scipy.special import erf

exe, wd = os.path.abspath(sys.argv[1]), sys.argv[2]
os.makedirs(wd, exist_ok=True); os.chdir(wd)
fails = 0


def check(name, ok, info=''):
    global fails
    print(('PASS ' if ok else 'FAIL ') + name + (f' ({info})' if info else ''))
    fails += not ok


def gds(path, polys):
    """One cell, layer 1/0, 1 nm units."""
    def real8(v):
        e = 64
        while v >= 1: v /= 16; e += 1
        while v < 1 / 16: v *= 16; e -= 1
        return struct.pack('>Q', (e << 56) | int(round(v * 2**56)))
    rec = lambda t, d=b'': struct.pack('>HH', len(d) + 4, t) + d
    o = rec(0x0002, struct.pack('>h', 600)) + rec(0x0102, bytes(24)) + rec(0x0206, b'LIB\0')
    o += rec(0x0305, real8(1e-3) + real8(1e-9)) + rec(0x0502, bytes(24)) + rec(0x0606, b'TOP\0')
    for p in polys:
        xy = [c for q in p + p[:1] for c in q]
        o += rec(0x0800) + rec(0x0D02, b'\0\1') + rec(0x0E02, b'\0\0') + rec(0x1003, struct.pack(f'>{len(xy)}i', *xy)) + rec(0x1100)
    open(path, 'wb').write(o + rec(0x0700) + rec(0x0400))


rect = lambda x1, y1, x2, y2: [(x1, y1), (x2, y1), (x2, y2), (x1, y2)]


def run(inp, out, **kw):
    for f in (out, out + '.shots.csv', out + '.report.txt'):
        if os.path.exists(f): os.remove(f)
    r = subprocess.run([exe, inp, out, 'layer=1/0', 'passes=50'] + [f'{k}={v}' for k, v in kw.items()], capture_output=True, text=True)
    rep = {} if not os.path.exists(out + '.report.txt') else dict(t.split('=', 1) for l in open(out + '.report.txt') for t in ([l.strip()] if l.count('=') == 1 else l.split()) if '=' in t)
    return r.returncode, rep


def shots(out):
    p = out + '.shots.csv'
    if not os.path.exists(p): return None
    return np.atleast_2d(np.loadtxt(p, delimiter=',', skiprows=1))


def dose_map(s, px, nx, ny):
    D = np.zeros((ny, nx))
    for _, _, _, x, y, w, h, d, _ in s:
        D[int(round(y / px)):int(round((y + h) / px)), int(round(x / px)):int(round((x + w) / px))] += d / 100.0
    return D


def gauss(D, sig):
    r = int(np.ceil(5 * sig)); i = np.arange(-r, r + 1); q = 1 / (np.sqrt(2) * sig)
    k = 0.5 * (erf((i + .5) * q) - erf((i - .5) * q)); k /= k.sum()
    return convolve1d(convolve1d(D, k, axis=0, mode='constant'), k, axis=1, mode='constant')


# 1. An isolated line that needs more than twice the base dose: the edges must print where they are drawn.
gds('line.gds', [rect(0, 0, 100, 6000), rect(3000, 0, 3100, 6000)])
opt = dict(pixel_nm=10, sigma_short_nm=10, sigma_long_um=1, eta=1.5, tiled=1, pec_mode='edge', tol=0.01)
rc, rep = run('line.gds', 'line.oas', **opt)
s = shots('line.oas')
check('the tiled run writes its shots', s is not None and len(s) == int(rep['shots']))
if s is not None:
    D = dose_map(s, 10, 310, 600); E = (gauss(D, 1.0) + 1.5 * gauss(D, 100.0)) / 2.5
    e = 0.5 * (E[:, 9] + E[:, 10])[150:450] / 0.5 - 1
    m = D[150:450, 0:10].max()       # away from the line ends, where the corners take all there is
    check('dose above 2 is written: edge exposure', m > 2.05 and abs(e).max() < 0.03, f'dose {m:.3f}, edge error {abs(e).max():.4f}')
    check('dose_rel_max of the report is what the shots hold', abs(float(rep['dose_rel_max']) - D.max()) < 1e-3, rep['dose_rel_max'])
rc, rep = run('line.gds', 'low.oas', dose_max=1.5, **opt)
check('a dose limit that is too low fails', rc == 1 and rep.get('pass') == 'false' and int(rep['clamped_pixels']) > 0, 'residual ' + rep.get('pec_residual_max', '-'))

# 2. The fog of a shape does not depend on how it is cut into polygons.
F = 10000
opt = dict(pixel_nm=100, sigma_short_nm=100, sigma_long_um=1, field_um=10, tiled=1, pec_mode='edge', eta_fog=0.2, fog_sigma_mm=0.02, tol=0.05)
tri = [(0, 0), (4 * F, 0), (4 * F, 4 * F)]
cut = []          # the same triangle in one piece per field
for j in range(4):
    cut.append([(j * F, j * F), ((j + 1) * F, j * F), ((j + 1) * F, (j + 1) * F)])
    cut += [rect(i * F, j * F, (i + 1) * F, (j + 1) * F) for i in range(j + 1, 4)]
dens = np.array([[1.0 if i > j else 0.5 if i == j else 0.0 for i in range(4)] for j in range(4)])
for name, one, many, rho in (('square', [rect(0, 0, 4 * F, 4 * F)], [rect(i * F, j * F, (i + 1) * F, (j + 1) * F) for i in range(4) for j in range(4)], np.ones((4, 4))),
                             ('triangle', [tri], cut, dens)):
    gds('one.gds', one); gds('many.gds', many)
    _, a = run('one.gds', 'one.oas', **opt); _, b = run('many.gds', 'many.oas', **opt)
    fog = 0.2 / 1.5 * gauss(rho, 2.0)
    get = lambda r: np.array([float(r.get('fog_background_' + k, 'nan')) for k in ('min', 'max')])
    check(f'fog of a large {name}', np.allclose(get(a), [fog.min(), fog.max()], rtol=2e-3), f"{get(a)} should be {fog.min():.5f} {fog.max():.5f}")
    A, B = shots('one.oas'), shots('many.oas')
    check(f'{name}: one polygon or many, the same doses', A is not None and B is not None and A.shape == B.shape and np.allclose(A, B, rtol=2e-4, atol=8), f"charge {a['total_charge_uC']} / {b['total_charge_uC']}")

# 3. pec_mode is used, and named in the report: in one field tiled=1 gives the doses of the run without it.
gds('small.gds', [rect(0, 0, 4000, 4000), rect(6000, 0, 6200, 4000), [(8000, 0), (11000, 0), (8000, 3000)]])
D = {}
for mode in ('legacy', 'edge'):
    for t in (0, 1):
        rc, rep = run('small.gds', f'{mode}{t}.oas', pixel_nm=20, sigma_long_um=1, pec_mode=mode, tiled=t, iters=8)
        s = shots(f'{mode}{t}.oas')
        D[mode, t] = None if s is None else dose_map(s, 20, 550, 200)
        if t: check(f'report of tiled {mode}', rep['mode'] == 'tiled_' + mode, 'mode=' + rep['mode'])
    d = np.inf if D[mode, 1] is None else abs(D[mode, 0] - D[mode, 1]).max()
    check(f'tiled {mode} = untiled {mode}', d < 2e-4, f'largest difference {d:.2g}')
check('the two corrections differ', D['legacy', 1] is not None and abs(D['legacy', 1] - D['edge', 1]).max() > 0.05)

# 4. the CSV: numbered through the fields, serpentine rows, none with no_csv=1
gds('pads.gds', [rect(i * 3000, j * 3000, i * 3000 + 1000, j * 3000 + 1000) for i in range(6) for j in range(6)])
opt = dict(pixel_nm=100, sigma_short_nm=50, sigma_long_um=1, field_um=6, tiled=1, pec_mode='edge', dac_bits=6)
run('pads.gds', 'pads.oas', **opt); s = shots('pads.oas')
ok = s is not None and (s[:, 0] == np.arange(len(s))).all() and (np.diff(s[:, 1]) >= 0).all() and len(set(s[:, 1])) == 9
if ok:
    for f in set(s[:, 1]):
        q = s[s[:, 1] == f]; ok = ok and (np.diff(q[:, 4]) >= 0).all()
        for y in set(q[:, 4]): d = np.diff(q[q[:, 4] == y][:, 3]); ok = ok and ((d < 0).all() if round(y / 100) & 1 else (d > 0).all())
check('order of the shots', bool(ok))
_, rep = run('pads.gds', 'nocsv.oas', no_csv=1, **opt)
check('no_csv=1', not os.path.exists('nocsv.oas.shots.csv') and rep.get('shots_csv') == '(none)')
sys.exit(fails)
