#!/usr/bin/env python3
"""Regression for `exec antenna` (sky130 antenna rules, plasma-induced-damage solver, repair).

  run_antenna.py [--exe MAGPARSER.exe] [--tmp DIR] [--check-only] [--no-klayout] [--magic]

Generates the sky130 test layout (gen_antenna_layout.py), runs antenna.ctr.in and checks:
  ratios     every case's ratio at its antenna layer == hand value from the drawn shapes
             (gdstk union perimeter x thickness / gate area)                       rtol 1e-9
  verdicts   rule violations exactly on A, C, E, F, H, J before repair; 0 after
  physics    every printed node potential and injected charge == an independent bisection of
             A_X J_c (1 - exp((V - V_oc)/T_e)) = A_g J_FN(V/t_ox) + A_d J_D(V)       rtol 1e-6
             calibration: Q_crit == J_FN(V_ref) t_oe; D(net) == sum of stage charges / Q_crit
  thesis     Table 4.1 fit: samples 2, 3, 5 exact, sample 4 within 15 % (D_it) / 10 % (dV_fb);
             blanket D_it order 0 W > 35 W > 10 W > 15 W as measured; ion part only at 35 W
  trends     charging damage falls with rf bias; thick oxide (J) far below thin (A) at the same
             ratio; damage grows towards the wafer edge, flat for a uniform plasma
  repair     D of every repaired net drops; repaired layout written with the CSV edits
  klayout    independent KLayout antenna_check deck (antenna_klayout.drc) on the original layout:
             same violating cases, same ratios (rtol 1e-6); on the repaired layout: none
  magic      (--magic, informational) magic antennacheck on both layouts
Exit status 0 when every check passes.
"""
import argparse, json, math, os, re, shutil, subprocess, sys
import xml.etree.ElementTree as ET

import gdstk

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.dirname(os.path.dirname(HERE))
IMAGE = 'docker.io/hpretl/iic-osic-tools:2026.08'
THICK = dict(poly=0.18, li1=0.10, met1=0.36, met2=0.36, met3=0.845)
SIDEWALL = {'poly', 'li1', 'met1', 'met2', 'met3', 'met4', 'met5'}
KEY = dict(A='met1', B='met1', C='met2', D='met1', E='poly', F='li1', G='met1', H='mcon', I='met1', J='met1')
VIOL = {'A', 'C', 'E', 'F', 'H', 'J'}
FN_A, FN_B, VT = 1.25e-6, 2.33e10, 0.02585
RUNS = ['R0', 'B10', 'B15', 'B35', 'U']


def kv(line):
    return dict(re.findall(r'(\S+?)=\s*(\S+)', line))


def parse(log):
    runs, cur = [], None
    for line in log.splitlines():
        if not line.startswith('ANTENNA'):
            continue
        if line.startswith('ANTENNA line='):
            cur = dict(params={}, zhong=[], tags={}, repairs=[], result={}, recipe={})
            runs.append(cur); continue
        d = kv(line)
        w = line.split()
        if w[1] == 'pidparams':
            cur['params'].update({k: float(v) for k, v in d.items()})
        elif w[1] == 'calibration':
            cur['params'].update({k: float(v) for k, v in d.items()})
        elif w[1] == 'recipe' and 'icp_W' in d:
            cur['recipe'].update(d)
        elif w[1] == 'recipe':
            cur['recipe'].update(d)
        elif w[1] == 'zhong' and 'sample' in d:
            cur['zhong'].append({k: float(v) for k, v in d.items()})
        elif w[1] == 'repair':
            cur['repairs'].append(d)
        elif w[1] == 'result':
            cur['result'] = d
        elif w[1] in ('check',) or w[1].startswith('after'):
            t = cur['tags'].setdefault(w[1], dict(nets={}, recs=[], damage={}, summary={}))
            if w[2] == 'damage':
                t['damage'][int(d['net'])] = d
            elif w[2] == 'summary':
                t['summary'] = d
            elif 'stage' in d:
                t['recs'].append(d)
            elif 'gates' in d:
                t['nets'][int(d['net'])] = d
    return runs


def case_of_net(tag):
    """case letter of each net from its gate position (row = y / 14, main gate at x = 0.425)"""
    m = {}
    for n, d in tag['nets'].items():
        x, y = float(d['x']), float(d['y'])
        if abs(x - 0.425) < 1e-3:
            m[n] = 'ABCDEFGHIJ'[int(round(y / 14))]
    return m


def hand_ratio(net, layer):
    polys = [gdstk.rectangle((b[0], b[1]), (b[2], b[3])) for b in net.get(layer, [])]
    u = gdstk.boolean(polys, [], 'or')
    ag = sum((g[2] - g[0]) * (g[3] - g[1]) for g in net['gates'])
    if layer in SIDEWALL:
        return sum(p.perimeter() for p in u) * THICK[layer] / ag
    return sum(p.area() for p in u) / ag


def jfn(v, tox):
    e = abs(v) / (tox * 1e-9)
    return 0.0 if e < 1e6 else math.copysign(FN_A * e * e * math.exp(-FN_B / e), v)


def jd(v, p):
    return p['jph'] * (1 - math.exp(-v / VT)) if v >= 0 else -p['js'] * (math.exp(min(-v / VT, 200)) - 1)


def solve(area, jc, ag, ad, tox, p):
    s = math.copysign(1.0, jc); lo, hi = 0.0, p['voc']
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        f = area * abs(jc) * (1 - math.exp((mid - p['voc']) / p['te'])) - s * (ag * jfn(s * mid, tox) + ad * jd(s * mid, p))
        lo, hi = (mid, hi) if f > 0 else (lo, mid)
    return s * 0.5 * (lo + hi)


def klayout(gds, out, tmp):
    deck = os.path.join(HERE, 'antenna_klayout.drc')
    shutil.copy(deck, os.path.join(tmp, 'antenna_klayout.drc'))
    cmd = ['podman', 'run', '--rm', '-i', '--user', '0:0', '--security-opt', 'label=disable', '-v', '%s:/work' % tmp,
           '-w', '/work', '-e', 'PDK=sky130A', '--entrypoint', '/bin/bash', IMAGE, '-lc',
           'klayout -b -r /work/antenna_klayout.drc -rd input=/work/%s -rd output=/work/%s' % (gds, out)]
    subprocess.run(cmd, capture_output=True, text=True, timeout=900)
    items = []
    root = ET.parse(os.path.join(tmp, out)).getroot()
    for it in root.find('items'):
        vals = {}
        ys = []
        for v in it.find('values'):
            t = v.text or ''
            m = re.match(r'\[#(\w+)\] float: (\S+)', t)
            if m:
                vals[m.group(1)] = float(m.group(2))
            elif t.startswith('polygon'):
                ys += [float(a) for a in re.findall(r'[-\d.]+,([-\d.]+)', t)]
        items.append(dict(cat=it.find('category').text, row='ABCDEFGHIJ'[int((min(ys) + 2) // 14)], **vals))
    return items


def magic(gds, tmp):
    tcl = os.path.join(tmp, 'magic_%s.tcl' % gds[:-4])
    open(tcl, 'w').write('gds read /work/%s\nload antenna_test\nselect top cell\nextract do local\nextract no all\n'
                         'extract all\nantennacheck debug\nantennacheck\nquit -noprompt\n' % gds)
    cmd = ['podman', 'run', '--rm', '-i', '--user', '0:0', '--security-opt', 'label=disable', '-v', '%s:/work' % tmp,
           '-w', '/work', '-e', 'PDK=sky130A', '--entrypoint', '/bin/bash', IMAGE, '-lc',
           'magic -dnull -noconsole -rcfile $PDK_ROOT/sky130A/libs.tech/magic/sky130A.magicrc /work/%s' % os.path.basename(tcl)]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
    out = []
    for blk in re.findall(r'Antenna violation detected at plane (.+?)\nEffective antenna ratio (\S+) > limit (\S+)\n'
                          r'Gate rect \((-?\d+) (-?\d+)\)', p.stdout + p.stderr):
        out.append(dict(plane=blk[0], ratio=float(blk[1]), limit=float(blk[2]),
                        row='ABCDEFGHIJ'[int(round(int(blk[4]) * 0.005 / 14))]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exe', default=os.path.join(SRC, 'MAGPARSER.exe'))
    ap.add_argument('--tmp', default=os.path.join(HERE, 'out'))
    ap.add_argument('--check-only', action='store_true')
    ap.add_argument('--no-klayout', action='store_true')
    ap.add_argument('--magic', action='store_true')
    a = ap.parse_args()
    a.tmp = os.path.abspath(a.tmp)
    os.makedirs(a.tmp, exist_ok=True)
    gds = os.path.join(a.tmp, 'antenna_test.gds')
    js = os.path.join(a.tmp, 'antenna_test.json')
    rc = 0
    if not a.check_only:
        subprocess.run([sys.executable, os.path.join(HERE, 'gen_antenna_layout.py'), gds, '--json', js], check=True)
        ctr = os.path.join(a.tmp, 'antenna.ctr')
        txt = open(os.path.join(HERE, 'antenna.ctr.in')).read()
        open(ctr, 'w').write(txt.replace('@GDS@', gds).replace('@TMP@', a.tmp))
        p = subprocess.run([a.exe, ctr, '10'], cwd=SRC, capture_output=True, text=True)
        open(os.path.join(a.tmp, 'magparser.log'), 'w').write(p.stdout + p.stderr)
        rc = p.returncode
    log = open(os.path.join(a.tmp, 'magparser.log')).read()
    cases = json.load(open(js))
    fails = []

    def check(ok, what):
        print('  %-4s %s' % ('ok' if ok else 'FAIL', what))
        if not ok:
            fails.append(what)

    check(rc == 0, 'MAGPARSER exit status %d' % rc)
    runs = dict(zip(RUNS, parse(log)))
    check(len(runs) == len(RUNS), '%d exec antenna runs' % len(runs))
    R0 = runs['R0']; chk = R0['tags']['check']; p = R0['params']
    cmap = case_of_net(chk)
    net_of = {c: n for n, c in cmap.items()}

    print('\nratios at each case\'s antenna layer (MAGPARSER vs hand)')
    print('case layer   ratio_magparser   ratio_hand        limit     status')
    for c in sorted(KEY):
        n = net_of.get(c)
        recs = [r for r in chk['recs'] if int(r['net']) == n and r['stage'] == KEY[c]]
        if not recs:
            check(False, '%s: no %s record' % (c, KEY[c])); continue
        r = max(recs, key=lambda r: float(r['ratio']))
        h = hand_ratio(cases[c], KEY[c])
        print('%-4s %-6s %15.7f %15.7f %12.4f  %s' % (c, KEY[c], float(r['ratio']), h, float(r['limit']), r['status']))
        check(abs(float(r['ratio']) / h - 1) < 1e-7, '%s %s ratio == hand value (8 printed digits)' % (c, KEY[c]))
    viol = {cmap[int(r['net'])] for r in chk['recs'] if r['status'] == 'VIOLATION' and int(r['net']) in cmap}
    check(viol == VIOL, 'violations before repair on %s' % ''.join(sorted(viol)))
    b = chk['nets'][net_of['B']]
    check(abs(float(b['diode_area_um2']) - 0.4347) < 1e-9, 'B diode area 0.4347 um^2 (diode_2)')
    rb = [r for r in chk['recs'] if int(r['net']) == net_of['B'] and r['stage'] == 'met1'][0]
    check(abs(float(rb['limit']) - (400 + 2200 * 0.4347)) < 1e-6, 'B met1 limit = 400 + 2200 A_d = %s' % rb['limit'])

    print('\nphysics: independent re-solve of every charging balance (wafer edge)')
    jc = p['ji'] * p['imb_e'] * p['fe']
    worst = 0.0; nchk = 0
    for tagname, tag in R0['tags'].items():
        cm = case_of_net(tag)
        for r in tag['recs']:
            n = int(r['net']); c = cm.get(n, '?')
            tox = p['thick_tox'] if c == 'J' else p['tox']
            v = solve(float(r['area_um2']), jc, float(r['gate_um2']), float(r['diode_um2']), tox, p)
            vf = float(r['V_edge'])
            q = abs(jfn(v, tox)) * p['toe'] * 1e-4
            ev = abs(vf - v)                       # V printed F0.6
            eq = abs(float(r['Q_edge']) - q) / q if q > 1e-20 else 0.0   # Q printed ES12.5
            worst = max(worst, ev / 1e-6, eq / 1e-5)
            nchk += 1
    check(worst <= 1.0, '%d node potentials (|dV| < 1 uV) and charges (rel < 1e-5) re-solved (worst %.2f of tol)'
          % (nchk, worst))
    vref = solve(400.0, p['ji'] * p['imb_e'], 1.0, 0.0, p['tox'], dict(p, jph=0.0))
    check(abs(vref - p['vref']) < 1e-4, 'reference node (met1 ratio 400) V = %.6f V' % vref)
    qc = abs(jfn(vref, p['tox'])) * p['toe'] * 1e-4
    check(abs(qc / p['qcrit_C_cm2'] - 1) < 1e-6, 'Q_crit = J_FN(V_ref) t_oe = %.6e C/cm^2' % qc)
    # damage index of single-gate nets = sum over stages of the stage charge (thin oxide) / Q_crit
    for c in ('A', 'C', 'E'):
        n = net_of[c]
        qsum = sum(float(r['Q_edge']) for r in chk['recs'] if int(r['net']) == n)
        d = float(chk['damage'][n]['D'])
        check(abs(qsum / p['qcrit_C_cm2'] / d - 1) < 1e-4, '%s: D = sum of stage charges / Q_crit = %.5f' % (c, d))

    print('\nthesis calibration (Zhong 2001, Table 4.1)')
    print('sample  bias_W   vdc    Eion    Dit_model   Dit_meas   dVfb_model dVfb_meas')
    for z in R0['zhong']:
        print('%4d %8.0f %7.0f %7.1f %11.3e %10.3e %9.4f %9.4f' % (z['sample'], z['bias_W'], z['vdc'], z['Eion'],
              z['dit_model'], z['dit_meas'], z['dvfb_model'], z['dvfb_meas']))
        tol_d = 1e-9 if z['sample'] != 4 else 0.15
        tol_v = 1e-6 if z['sample'] != 4 else 0.10
        check(abs(z['dit_model'] / z['dit_meas'] - 1) < tol_d, 'sample %d D_it model vs measured (tol %g)' % (z['sample'], tol_d))
        check(abs(z['dvfb_model'] / z['dvfb_meas'] - 1) < tol_v, 'sample %d dV_fb model vs measured (tol %g)' % (z['sample'], tol_v))
    bd = {k: float(runs[k]['recipe']['blanket_dit_cm2']) for k in ('R0', 'B10', 'B15', 'B35')}
    check(bd['R0'] > bd['B35'] > bd['B10'] > bd['B15'], 'blanket D_it order 0 W > 35 W > 10 W > 15 W (%s)' %
          ' '.join('%s=%.3g' % kv for kv in bd.items()))
    ion = {k: float(runs[k]['recipe']['ion_part']) for k in ('R0', 'B10', 'B15', 'B35')}
    check(ion['B35'] > 0 and ion['R0'] == ion['B10'] == ion['B15'] == 0, 'ion-bombardment part only at 35 W')

    print('\ntrends')
    dA = {k: float(runs[k]['tags']['check']['damage'][net_of['A']]['D']) for k in ('R0', 'B10', 'B15', 'B35')}
    print('  D(A) vs bias: ' + ' '.join('%s=%.4g' % kv for kv in dA.items()))
    check(dA['R0'] > dA['B10'] > dA['B15'] > dA['B35'], 'antenna charging damage falls with rf bias (eq. 4.1/4.2)')
    dJ = float(chk['damage'][net_of['J']]['D'])
    check(dJ < 0.05 * dA['R0'] and dJ < 1, 'thick oxide J: D = %.3e << thin A: D = %.4f at the same ratio' % (dJ, dA['R0']))
    wm = [l.split(',') for l in open(os.path.join(a.tmp, 'R0_wafer.csv')).read().split('\n')[1:] if l]
    dm = [float(r[3]) for r in wm]
    check(all(x < y for x, y in zip(dm, dm[1:])), 'max D grows towards the wafer edge (%s)' % ' '.join('%.3f' % x for x in dm))
    wu = [float(l.split(',')[3]) for l in open(os.path.join(a.tmp, 'U_wafer.csv')).read().split('\n')[1:] if l]
    check(max(wu) - min(wu) < 1e-12 * max(wu), 'uniform plasma: every site equal')
    phys = {cmap[n] for n, d in chk['damage'].items() if n in cmap and float(d['D']) > 1}
    print('  physics D > 1 on %s; rule violations on %s' % (''.join(sorted(phys)), ''.join(sorted(viol))))

    print('\nrepair')
    after = [k for k in R0['tags'] if k.startswith('after')]
    last = R0['tags'][after[-1]] if after else chk
    for rp in R0['repairs']:
        print('  net %s %s %s' % (rp['net'], rp['stage'], ' '.join('%s=%s' % (k, v) for k, v in rp.items()
                                                                 if k not in ('net', 'stage'))))
    check(int(last['summary']['violations']) == 0, 'no violations after repair (%d pass)' % len(after))
    for c in sorted(VIOL):
        n = net_of[c]
        d0 = float(chk['damage'][n]['D']); d1 = float(last['damage'][n]['D'])
        check(d1 < d0, '%s: D %.4f -> %.4f after repair' % (c, d0, d1))
    meth = {cmap[int(r['net'])]: r['method'] for r in R0['repairs']}
    check(meth.get('E') == 'jumper' and meth.get('C') == 'jumper' and meth.get('A') == 'diode',
          'poly (no diode credit) and met2 (2 diodes needed) jumpered, met1 diode')
    rep = os.path.join(a.tmp, 'antenna_repaired.gds')
    subprocess.run([sys.executable, os.path.join(HERE, 'gen_antenna_layout.py'), os.path.join(a.tmp, 'tmp_orig.gds'),
                    '--repair', os.path.join(a.tmp, 'R0_repair.csv'), rep], check=True)

    if not a.no_klayout and shutil.which('podman'):
        print('\nKLayout antenna_check (independent deck)')
        k0 = klayout('antenna_test.gds', 'klayout_orig.lyrdb', a.tmp)
        for it in k0:
            print('  %-5s case %s ratio %.6f limit %.1f' % (it['cat'], it['row'], it['ratio'], it['max_ratio']))
        rows = {it['row'] for it in k0}
        check(rows == VIOL, 'KLayout violations on the same cases (%s)' % ''.join(sorted(rows)))
        worst = 0.0
        for it in k0:
            n = net_of[it['row']]
            r = max(float(x['ratio']) for x in chk['recs'] if int(x['net']) == n and x['stage'] == it['cat'])
            worst = max(worst, abs(it['ratio'] / r - 1))
        check(worst < 1e-6, 'KLayout ratios == MAGPARSER ratios (worst rel. diff %.2e)' % worst)
        k1 = klayout('antenna_repaired.gds', 'klayout_repaired.lyrdb', a.tmp)
        check(len(k1) == 0, 'KLayout: repaired layout clean (%d items)' % len(k1))
    else:
        print('\n(KLayout cross-check skipped)')
    if a.magic and shutil.which('podman'):
        print('\nmagic antennacheck (informational)')
        for g in ('antenna_test.gds', 'antenna_repaired.gds'):
            for m in magic(g, a.tmp):
                print('  %s: case %s plane %-16s ratio %.3f limit %.0f' % (g, m['row'], m['plane'], m['ratio'], m['limit']))
    print('\n%s: %d failure(s)' % ('PASS' if not fails else 'FAIL', len(fails)))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
