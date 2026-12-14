#!/usr/bin/env python3
"""Wafer-warpage regression for `exec waferwarp` (MAGPARSER -> NASTRAN MODERN).

  run_waferwarp.py [--exe MAGPARSER.exe] [--nastran NASTRAN_EXE] [--tmp DIR]

Generates the TSV die (gen_tsv_die.py), runs waferwarp.ctr.in, and checks every case against
closed forms computed here, independently of the Fortran (biaxial Voigt mixing, Timoshenko's
bimetal formula, Stoney's formula):

  U, S  uniform density: NASTRAN bow == Timoshenko bow          rtol 1e-4 (7-digit listing)
        Fortran laminate closed form == Timoshenko               rtol 1e-9
  S     |1 - Timoshenko/Stoney| decreases with d/t, < 3% at d/t = 0.008
  M     stepped dies + edge exclusion (no closed form): mesh ladder nr = 6, 12, 24, 48:
        successive differences shrink (ratio >= 2), finest within 0.5% of the Richardson
        extrapolate, and 0 < bow / bow_uniform(f_die) < 1
  T     in-die tile map vs die-average map on the same mesh: within 2%

Exit status 0 when every check passes.
"""
import argparse, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.dirname(os.path.dirname(HERE))
SI = (130000.0, 0.28, 2.6e-6)
CU = (110000.0, 0.34, 17.0e-6)
OX = (71000.0, 0.16, 0.5e-6)


def mix(fc, fo):
    """biaxial Voigt (iso-strain in plane): M = sum f M, alpha = sum f M alpha / M"""
    fs = 1 - fc - fo
    M = [E / (1 - nu) for E, nu, _ in (CU, OX, SI)]
    f = (fc, fo, fs)
    Mm = sum(fi * Mi for fi, Mi in zip(f, M))
    a = sum(fi * Mi * m[2] for fi, Mi, m in zip(f, M, (CU, OX, SI))) / Mm
    return Mm, a


def timoshenko(M1, t1, M2, t2, deps):
    """Timoshenko (1925) bimetal curvature, biaxial moduli; layer 2 on top, deps = (a2-a1) dT.
    Returns kappa = d2w/dr2 (z up): positive when the top layer shrinks more."""
    m = t1 / t2; n = M1 / M2; h = t1 + t2
    return -6 * deps * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m * m + 1 / (m * n))))


def stoney(Ms, ts, Mf, tf, deps):
    return -6 * Mf * deps * tf / (Ms * ts * ts)


def parse(log):
    cases = {}
    cur = None
    for line in log.splitlines():
        if not line.startswith('WAFERWARP'):
            continue
        kv = dict(re.findall(r'(\S+?)=\s*(\S+)', line))
        if 'liner_share' in kv:
            cur = {'liner_share': float(kv['liner_share'])}
        elif 'deck' in kv:
            name = os.path.basename(kv['deck'])[:-4]
            cases[name] = cur
            cur.update(f_die=float(kv['f_die']), f_wafer=float(kv['f_wafer']))
        elif 'kappa_laminate' in kv:
            cur.update(bow_lam=float(kv['bow_laminate_um']), bow_st=float(kv['bow_stoney_um']))
        elif 'bow_um' in kv:
            cur.update(bow=float(kv['bow_um']), warp=float(kv['warp_um']), time=float(kv['time']))
    return cases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exe', default=os.path.join(SRC, 'MAGPARSER.exe'))
    ap.add_argument('--nastran', default=None, help='sets NASTRAN_EXE')
    ap.add_argument('--tmp', default=os.path.join(HERE, 'out'))
    ap.add_argument('--check-only', action='store_true', help='re-check TMP/magparser.log, no run')
    a = ap.parse_args()
    os.makedirs(a.tmp, exist_ok=True)
    if a.check_only:
        log = open(os.path.join(a.tmp, 'magparser.log')).read()
        return check_log(log, 0)
    die = os.path.join(a.tmp, 'tsv_die.oas')
    subprocess.run([sys.executable, os.path.join(HERE, 'gen_tsv_die.py'), die], check=True)
    ctr = os.path.join(a.tmp, 'waferwarp.ctr')
    txt = open(os.path.join(HERE, 'waferwarp.ctr.in')).read()
    open(ctr, 'w').write(txt.replace('@DIE@', die).replace('@TMP@', os.path.abspath(a.tmp)))
    env = dict(os.environ)
    if a.nastran:
        env['NASTRAN_EXE'] = a.nastran
    p = subprocess.run([a.exe, ctr, '10'], cwd=SRC, env=env, capture_output=True, text=True)
    open(os.path.join(a.tmp, 'magparser.log'), 'w').write(p.stdout + p.stderr)
    return check_log(p.stdout, p.returncode)


def check_log(log, rc):
    cases = parse(log)
    fails = []

    def check(ok, what):
        print('  %-4s %s' % ('ok' if ok else 'FAIL', what))
        if not ok:
            fails.append(what)

    check(rc == 0, 'MAGPARSER exit status %d' % rc)
    R = 150000.0; d = 50.0; dT = -375.0
    Msi = SI[0] / (1 - SI[1])
    thick = {'U1': 775, 'U2': 775, 'S1': 150, 'S2': 400, 'S3': 1600, 'S4': 6400}
    print('\ncase  t_um   d/ts     f      bow_nastran   bow_timoshenko  bow_stoney    nas/timo     timo/stoney')
    st_err = []
    for c, t in thick.items():
        if c not in cases or 'bow' not in cases[c]:
            check(False, '%s missing' % c); continue
        r = cases[c]; f = r['f_die']; ls = r['liner_share']
        Mf, af = mix(f * (1 - ls), f * ls)
        ts = t - d
        kt = timoshenko(Msi, ts, Mf, d, (af - SI[2]) * dT)
        ks = stoney(Msi, ts, Mf, d, (af - SI[2]) * dT)
        bt, bs = -kt * R * R / 2, -ks * R * R / 2
        print('%-4s %5d  %.4f  %.5f  %13.6e  %13.6e  %13.6e  %.7f  %.6f' %
              (c, t, d / ts, f, r['bow'], bt, bs, r['bow'] / bt, bt / bs))
        check(abs(r['bow'] / bt - 1) < 1e-4, '%s NASTRAN bow vs Timoshenko (rtol 1e-4)' % c)
        check(abs(r['bow_lam'] / bt - 1) < 1e-9, '%s Fortran laminate vs Timoshenko (rtol 1e-9)' % c)
        check(abs(r['bow_st'] / bs - 1) < 1e-9, '%s Fortran Stoney vs Stoney (rtol 1e-9)' % c)
        if c[0] == 'S':
            st_err.append(abs(1 - bt / bs))
    check(all(x > y for x, y in zip(st_err, st_err[1:])) and st_err and st_err[-1] < 0.03,
          'Stoney error decreases with d/t, < 3%% at d/ts = %.4f (%s)' % (d / 6350, ' '.join('%.4f' % e for e in st_err)))
    print('\nmesh ladder (stepped dies, edge exclusion 3 mm, die-average map)')
    print('case  nr   nt    f_wafer   bow_nastran    diff        ratio    time_s')
    ms = [cases.get(k) for k in ('M1', 'M2', 'M3', 'M4')]
    if all(m and 'bow' in m for m in ms):
        b = [m['bow'] for m in ms]
        for k, m in enumerate(ms):
            dd = b[k] - b[k - 1] if k else float('nan')
            rr = (b[k - 1] - b[k - 2]) / dd if k >= 2 else float('nan')
            print('M%d   %3d  %4d  %.6f  %13.6e  %11.4e  %7.3f  %6.1f' % (k + 1, 6 * 2 ** k, 24 * 2 ** k, m['f_wafer'], b[k], dd, rr, m['time']))
        d1, d2, d3 = b[1] - b[0], b[2] - b[1], b[3] - b[2]
        check(abs(d2) * 2 <= abs(d1) and abs(d3) * 2 <= abs(d2), 'mesh differences shrink by >= 2 per refinement')
        q = d2 / d3
        order = math.log(abs(q), 2) if q > 0 else float('nan')
        bx = b[3] + d3 / (q - 1)
        print('observed order %.2f, Richardson extrapolate %.6e, finest error %.3f%%' % (order, bx, 100 * abs(b[3] / bx - 1)))
        check(abs(b[3] / bx - 1) < 0.005, 'finest mesh within 0.5% of the Richardson extrapolate')
        bu = ms[3]['bow_lam']
        f_d, f_w = ms[3]['f_die'], ms[3]['f_wafer']
        Mf, af = mix(f_w, 0.0)
        bw = -timoshenko(Msi, 725.0, Mf, d, (af - SI[2]) * dT) * R * R / 2
        print('bow / bow_uniform(f_die=%.4f) = %.4f   bow / bow_uniform(f_wafer=%.4f) = %.4f' % (f_d, b[3] / bu, f_w, b[3] / bw))
        check(0 < b[3] / bu < 1, '0 < bow / bow_uniform(f_die) < 1')
        if cases.get('T4') and 'bow' in cases['T4']:
            bt4 = cases['T4']['bow']
            print('T4 (16x16 tile map) bow %.6e, vs M4 %.4f' % (bt4, bt4 / b[3]))
            check(abs(bt4 / b[3] - 1) < 0.02, 'tile map vs die-average map within 2%')
        else:
            check(False, 'T4 missing')
    else:
        check(False, 'mesh ladder cases missing')
    print('\n%s: %d failure(s)' % ('PASS' if not fails else 'FAIL', len(fails)))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
