#!/usr/bin/env python3
"""E-beam PEC regression for `exec ebeampec` (MAGPARSER -> src/ebeampec/ebeampec.py).

  run_ebeampec.py [--exe MAGPARSER.exe] [--tmp DIR] [--host spark-bc08.local | --host none]
                  [--cuphoton-python PY] [--bench] [--check-only]

Generates the test layout (gen_pec_patterns.py), runs ebeampec.ctr.in and checks every case
against closed forms computed here, independently of the driver. PSF alpha = 0.03, beta = 30 um,
eta = 0.7 (unit-integral Gaussians exp(-r^2/s^2)/(pi s^2), weights 1/(1+eta), eta/(1+eta)).

  L10  isolated line w = 0.1: uniform-dose edge energy E1 = [erf(w/a) + eta erf(w/b)] / (2(1+eta)),
       PEC dose 0.5 / E1                                           rtol 1e-4 (grid, h = beta/10)
  P11  600 um pad (half-plane): edge energy 1/2 at dose 1, PEC dose 1               atol 1e-8
  G12  grating w/p = 0.25: centre-line dose (1+eta)/(1+2 eta w/p) (the classic analytic PEC
       result), centre-line uniform-dose edge energy [1 + 2 eta w/p] / (2(1+eta))   rtol 1e-4;
       grating-edge lines get more dose than the centre, less than an isolated line
  F13  pad + line 1 um away: line dose < far-line dose (finite-length erf closed form, exact
       mode to 1e-9); grid vs all-exact erf doses within 3e-4 at h = 3 um and second order in h
       (h = 1.5 um: ratio 3..8, observed order ~2.4); 64 log dose classes: edge rms < 1e-3
  H14  healed L-polygon: no shared edge used as a control point, all edges at threshold
  G12N correct=0: after == before, no solve
  C15  60k-shape synthetic chip: residual < 1e-8; GPU host doses == CPU doses (rtol 1e-8)
  CAL  cuPhoton PSF calibration (xpois.solve_constant_kernel) on a synthetic exposure of a
       random pattern (pixel 2 um): beta within 0.2 %, eta within 0.1 %

--bench: driver-only CPU vs GPU timings on larger synthetic chips (not a pass/fail check).
Exit status 0 when every check passes.
"""
import argparse, glob, math, os, re, subprocess, sys, time

import numpy as np
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.dirname(os.path.dirname(HERE))
DRIVER = os.path.join(SRC, 'ebeampec', 'ebeampec.py')
AL, BE, ETA, T = 0.03, 30.0, 0.7, 0.5
W = [1 / (1 + ETA), ETA / (1 + ETA)]
S = [AL, BE]


def parse(log):
    """EBEAMPEC lines -> {case prefix: {key: value}}"""
    cases, cur = {}, {}
    for line in log.splitlines():
        if not line.startswith('EBEAMPEC'):
            continue
        kv = dict(re.findall(r'(\S+?)=\s*(\S+)', line))
        if line.startswith('EBEAMPEC line='):
            cur = {'layer': kv.get('layer'), 'boxes': int(kv.get('boxes', 0))}
            continue
        tag = line.split()[1]
        for k, v in kv.items():
            cur[tag + '.' + k if tag in ('before', 'after', 'dose', 'time') else k] = v
        if 'dose_file' in kv:
            cases[os.path.basename(kv['dose_file'])[:-5]] = cur
    return cases


def load(tmp, name):
    B = np.loadtxt(os.path.join(tmp, name + '.shapes'), ndmin=2)
    D = np.loadtxt(os.path.join(tmp, name + '.dose'), ndmin=2)
    return B, D


def find(B, x, y):
    i = np.nonzero((B[:, 0] <= x) & (B[:, 2] >= x) & (B[:, 1] <= y) & (B[:, 3] >= y))[0]
    if i.size != 1:
        raise KeyError('no unique box at (%g, %g)' % (x, y))
    return int(i[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exe', default=os.path.join(SRC, 'MAGPARSER.exe'))
    ap.add_argument('--tmp', default=os.path.join(HERE, 'out'))
    ap.add_argument('--host', default='spark-bc08.local', help="GPU ssh host, or 'none'")
    ap.add_argument('--cuphoton-python', default=os.path.expanduser('~/venv_cuphoton_host/bin/python'),
                    help='local interpreter with cuphoton (CPU calibration); remote uses ~/venv_cuphoton')
    ap.add_argument('--bench', action='store_true')
    ap.add_argument('--check-only', action='store_true', help='re-check TMP/magparser.log, no run')
    a = ap.parse_args()
    tmp = os.path.abspath(a.tmp)
    os.makedirs(tmp, exist_ok=True)
    gpu = a.host and a.host != 'none'
    rc = 0
    if not a.check_only:
        oas = os.path.join(tmp, 'pec.oas')
        subprocess.run([sys.executable, os.path.join(HERE, 'gen_pec_patterns.py'), oas], check=True)
        txt = open(os.path.join(HERE, 'ebeampec.ctr.in')).read()
        txt = txt.replace('@OAS@', oas).replace('@TMP@', tmp).replace('@HOST@', a.host or '')
        txt = txt.replace('@GPU@', '' if gpu else '# no GPU host: ')
        ctr = os.path.join(tmp, 'ebeampec.ctr')
        open(ctr, 'w').write(txt)
        p = subprocess.run([a.exe, ctr, '10'], cwd=SRC, capture_output=True, text=True)
        open(os.path.join(tmp, 'magparser.log'), 'w').write(p.stdout + p.stderr)
        rc = p.returncode
    log = open(os.path.join(tmp, 'magparser.log')).read()
    fails = check_log(log, rc, tmp, gpu)
    fails += check_calibration(a, gpu)
    if a.bench:
        bench(a, tmp, gpu)
    print('\n%s: %d failure(s)' % ('PASS' if not fails else 'FAIL', len(fails)))
    for f in fails:
        print('  FAILED:', f)
    return 1 if fails else 0


def check_log(log, rc, tmp, gpu):
    cases = parse(log)
    fails = []

    def check(ok, what):
        print('  %-4s %s' % ('ok' if ok else 'FAIL', what))
        if not ok:
            fails.append(what)

    def rel(x, y):
        return abs(x / y - 1)

    check(rc == 0, 'MAGPARSER exit status %d' % rc)
    need = ['L10', 'P11', 'G12', 'F13', 'F13X', 'F13H', 'F13Q', 'H14', 'G12N', 'C15'] + (['C15G', 'G12G'] if gpu else [])
    for c in need:
        check(c in cases, '%s present' % c)
    if any(c not in cases for c in need):
        return fails
    print('\ncase  boxes   matvecs  resid      dose min..max         edge E before (min..max)  CD err nm before -> after')
    for c in need:
        r = cases[c]
        print('%-5s %6d  %6s  %-9s  %8.5f .. %8.5f   %.5f .. %.5f      %7.3f -> %.4f' % (
            c, r['boxes'], r.get('matvecs', '-'), r['resid'], float(r['dose.min']), float(r['dose.max']),
            float(r['before.edge_energy_min']), float(r['before.max']), float(r['before.cd_err_nm']),
            float(r['after.cd_err_nm'])))
    print()
    # --- L10 isolated line
    w = 0.1
    E1 = sum(wk * 0.5 * erf(w / sk) for wk, sk in zip(W, S))
    B, D = load(tmp, 'L10')
    check(rel(D[0, 3], E1) < 1e-4, 'L10 uniform-dose edge energy %.9f vs erf closed form %.9f (rtol 1e-4)'
          % (D[0, 3], E1))
    check(rel(D[0, 1], T / E1) < 1e-4, 'L10 PEC dose %.9f vs 0.5/E1 = %.9f (rtol 1e-4)' % (D[0, 1], T / E1))
    # --- P11 half-plane
    B, D = load(tmp, 'P11')
    check(abs(D[0, 3] - 0.5) < 1e-8, 'P11 pad edge energy at dose 1 = %.12f (1/2, 1e-8)' % D[0, 3])
    check(abs(D[0, 1] - 1) < 1e-8, 'P11 pad PEC dose = %.12f (1, 1e-8)' % D[0, 1])
    # --- G12 grating
    B, D = load(tmp, 'G12')
    duty = 0.25
    ic = find(B, 6000.0 + 0.05, 0.0)                      # line k = 1500 starts at x = 6000
    d_classic = (1 + ETA) / (1 + 2 * ETA * duty)
    e_classic = (1 + 2 * ETA * duty) / (2 * (1 + ETA))
    check(rel(D[ic, 1], d_classic) < 1e-4, 'G12 centre-line dose %.9f vs (1+eta)/(1+2 eta w/p) = %.9f (rtol 1e-4)'
          % (D[ic, 1], d_classic))
    check(rel(D[ic, 3], e_classic) < 1e-4, 'G12 centre-line uniform-dose edge energy %.9f vs %.9f (rtol 1e-4)'
          % (D[ic, 3], e_classic))
    ie = find(B, 5400.05, 0.0)
    BL, DL = load(tmp, 'L10')
    check(D[ic, 1] < D[ie, 1] < DL[0, 1], 'G12 dose: centre %.5f < grating edge %.5f < isolated line %.5f'
          % (D[ic, 1], D[ie, 1], DL[0, 1]))
    # --- F13 pad + line
    B, D = load(tmp, 'F13')
    BX, DX = load(tmp, 'F13X')
    il, ifar, ipad = find(B, 1.05, 3000.0), find(B, 1000.05, 3000.0), find(B, -100.0, 3000.0)
    check(D[il, 1] < D[ifar, 1], 'F13 line next to pad %.5f < far line %.5f' % (D[il, 1], D[ifar, 1]))
    # the F13 lines are 200 um long: finite-length closed form (control point at the long-edge midpoint)
    E1f = sum(wk * 0.5 * erf(w / sk) * erf(100.0 / sk) for wk, sk in zip(W, S))
    check(rel(D[ifar, 1], T / E1f) < 1e-4, 'F13 far line dose %.9f vs 0.5/E1(L=200) = %.9f (rtol 1e-4)'
          % (D[ifar, 1], T / E1f))
    jl, jfar, jpad = find(BX, 1.05, 3000.0), find(BX, 1000.05, 3000.0), find(BX, -100.0, 3000.0)
    check(rel(DX[jfar, 1], T / E1f) < 1e-9, 'F13X exact far-line dose %.12f == 0.5/E1(L=200) (rtol 1e-9)'
          % DX[jfar, 1])
    BH, DH = load(tmp, 'F13H')
    kl, kfar, kpad = find(BH, 1.05, 3000.0), find(BH, 1000.05, 3000.0), find(BH, -100.0, 3000.0)
    e3 = max(rel(D[i, 1], DX[j, 1]) for i, j in ((il, jl), (ifar, jfar), (ipad, jpad)))
    e15 = max(rel(DH[i, 1], DX[j, 1]) for i, j in ((kl, jl), (kfar, jfar), (kpad, jpad)))
    check(e3 < 3e-4 and 3.0 < e3 / e15 < 8.0, 'F13 grid vs all-exact erf doses: max rel diff %.2e (h = 3 um), '
          '%.2e (h = 1.5 um), ratio %.2f (observed order %.2f; 3..8 accepted)' % (e3, e15, e3 / e15, math.log2(e3 / e15)))
    q = cases['F13Q']
    check(float(q['rms_rel']) < 1e-3, 'F13Q 64 log dose classes: edge rms %.2e (< 1e-3)' % float(q['rms_rel']))
    # --- H14 healed polygon
    h = cases['H14']
    check(int(h['interior_ctrl']) == 0 and h['boxes'] == 3, 'H14 healed L-pad: %d boxes, every box has a '
          'boundary control point' % h['boxes'])
    check(float(h['after.rms_rel']) < 1e-10, 'H14 every control point at threshold after PEC')
    # --- G12N no correction
    n = cases['G12N']
    check(n['matvecs'] == '0' and n['after.edge_energy_min'] == n['before.edge_energy_min'],
          'G12N correct=0: no solve, after == before')
    # --- C15 chip, CPU vs GPU
    c = cases['C15']
    check(float(c['resid']) < 1e-8, 'C15 60k shapes: residual %s (< 1e-8)' % c['resid'])
    if gpu:
        B, D = load(tmp, 'C15')
        BG, DG = load(tmp, 'C15G')
        same = np.array_equal(B, BG)
        dd = np.abs(DG[:, 1] / D[:, 1] - 1).max() if same else float('inf')
        check(same and dd < 1e-8, 'C15 GPU (%s) vs CPU doses: max rel diff %.2e (< 1e-8)'
              % (cases['C15G'].get('device', '?'), dd))
        B, D = load(tmp, 'G12')
        BG, DG = load(tmp, 'G12G')
        dd = np.abs(DG[:, 1] / D[:, 1] - 1).max()
        check(dd < 1e-8, 'G12 GPU vs CPU doses: max rel diff %.2e (< 1e-8)' % dd)
        print('\n  timing (s)   setup   solve   total   remote wall    matvecs')
        for k in ('C15', 'C15G'):
            r = cases[k]
            print('  %-10s %7s %7s %7s %10s %8s' % (k, r['time.setup_s'], r['time.solve_s'], r['time.total_s'],
                                                     r['time.remote_wall_s'], r.get('matvecs')))
    return fails


def check_calibration(a, gpu):
    """cuPhoton PSF calibration on a synthetic exposure, locally (CPU) and on the GPU host"""
    fails = []
    code = ("import sys,time,numpy as np; sys.path.insert(0, %r); import ebeampec as E; "
            "ref, img = E.synth_exposure((400, 400), 2.0, 0.03, 30.0, 0.7, noise=1e-3); t = time.perf_counter(); "
            "r = E.run_calibrate(ref, img, 2.0, 0.03, list(np.linspace(20, 40, 11)), kernel_half=60, backend=%r); "
            "print('CAL beta=%%.6f eta=%%.6f backend=%%s fits=%%d time=%%.2f' %% (r['beta'], r['eta'], r['backend'], "
            "r['fits'], time.perf_counter() - t))")
    runs = []
    if os.path.exists(a.cuphoton_python):
        runs.append(('host', [a.cuphoton_python, '-c', code % (os.path.dirname(DRIVER), 'cpu')]))
    if gpu:
        rdir = '/tmp/ebeampec_cal_%d' % os.getpid()
        subprocess.run(['ssh', '-o', 'BatchMode=yes', a.host, 'mkdir -p ' + rdir], check=True)
        subprocess.run(['scp', '-q', DRIVER, '%s:%s/' % (a.host, rdir)], check=True)
        runs.append((a.host, ['ssh', '-o', 'BatchMode=yes', a.host,
                              '~/venv_cuphoton/bin/python -c "%s"; rm -rf %s'
                              % (code % (rdir, 'cupy'), rdir)]))
    if not runs:
        print('  skip cuPhoton calibration (no cuphoton interpreter, no GPU host)')
    for where, cmd in runs:
        p = subprocess.run(cmd, capture_output=True, text=True)
        m = re.search(r'CAL beta=(\S+) eta=(\S+) backend=(\S+) fits=(\d+) time=(\S+)', p.stdout)
        if not m:
            print(p.stdout[-2000:], p.stderr[-2000:])
            fails.append('CAL on %s did not run' % where)
            print('  FAIL CAL on %s did not run' % where)
            continue
        b, e = float(m.group(1)), float(m.group(2))
        ok = abs(b / 30 - 1) < 2e-3 and abs(e / 0.7 - 1) < 1e-3
        print('  %-4s CAL cuPhoton xpois on %s (backend %s, %s fits, %ss): beta %.4f (30), eta %.5f (0.7)'
              % ('ok' if ok else 'FAIL', where, m.group(3), m.group(4), m.group(5), b, e))
        if not ok:
            fails.append('CAL on %s' % where)
    return fails


def bench(a, tmp, gpu):
    """driver-only timings: synthetic chips of growing size, CPU here vs GPU host"""
    print('\nbench: shapes  grid      backend  setup_s  solve_s  total_s  matvecs')
    for n, span in ((60000, 3000), (240000, 6000), (960000, 12000)):
        sh = os.path.join(tmp, 'bench_%d.shapes' % n)
        rng = np.random.default_rng(n)
        k = int(math.sqrt(n))
        pitch = span / k
        ii, jj = np.meshgrid(np.arange(k), np.arange(k))
        x = ii.ravel() * pitch; y = jj.ravel() * pitch
        w = rng.choice([0.05, 0.1, 0.2, 0.5], x.size); L = rng.uniform(1, 0.8 * pitch, x.size)
        rot = rng.random(x.size) < 0.5
        bw, bh = np.where(rot, L, w), np.where(rot, w, L)
        np.savetxt(sh, np.stack([x, y, x + bw, y + bh], 1), fmt='%.4f')
        for be, host in (('cpu', ''),) + ((('gpu', a.host),) if gpu else ()):
            out = os.path.join(tmp, 'bench_%d_%s' % (n, be))
            cmd = [sys.executable, DRIVER, 'correct', '--shapes', sh, '--out', out, '--backend', be, '--no-layout']
            if host:
                cmd += ['--host', host]
            p = subprocess.run(cmd, capture_output=True, text=True)
            rep = open(out + '.report').read() if os.path.exists(out + '.report') else ''
            kv = dict(re.findall(r'(\S+?)=(\S+)', rep))
            print('       %7d  %-9s %-7s  %7.2f  %7.2f  %7.2f  %s' % (
                n, kv.get('grid', '?'), be, float(kv.get('setup_s', 'nan')), float(kv.get('solve_s', 'nan')),
                float(kv.get('total_s', 'nan')), kv.get('matvecs', '?')))


if __name__ == '__main__':
    sys.exit(main())
