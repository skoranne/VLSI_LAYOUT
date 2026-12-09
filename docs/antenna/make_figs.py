#!/usr/bin/env python3
"""Generated parts of ch_antenna.tex (exec antenna: sky130 antenna rules, plasma-induced damage, repair).

  python3 docs/antenna/make_figs.py

data/ is copied from a `src/regress/antenna/run_antenna.py` run (regress/antenna/out):
  antenna_lines.log   the ANTENNA lines of magparser.log (runs R0, B10, B15, B35, U in that order)
  *_wafer*.csv        per-site worst damage index;  R0_repair.csv  repair edits;  antenna_test.json  shapes
gen/ receives plain-TikZ figures and LaTeX tables (no pgfplots needed).
"""
import csv, json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, GEN = os.path.join(HERE, 'data'), os.path.join(HERE, 'gen')
CASE = {1: 'A', 2: 'B', 3: 'C', 4: 'D', 5: 'E', 6: 'F', 7: 'G', 8: 'H', 9: 'I$_\\mathrm{drv}$', 10: 'I', 11: 'J'}
DESC = {'A': 'met1 line 50\\,$\\mu$m', 'B': 'A + diode 0.4347\\,$\\mu$m$^2$', 'C': 'met2 line 200\\,$\\mu$m',
        'D': 'met1 line 5\\,$\\mu$m', 'E': 'poly line 30\\,$\\mu$m', 'F': 'li1 line 40\\,$\\mu$m',
        'G': 'A driving two gates', 'H': '8 mcons', 'I': 'A + driver drain diffusion',
        'I$_\\mathrm{drv}$': 'driver gate of I', 'J': 'A on thick oxide (hvi)'}
RUNS = ['R0', 'B10', 'B15', 'B35', 'U']
BIAS = {'R0': 0, 'B10': 10, 'B15': 15, 'B35': 35}
COL = {'poly': 'red!60', 'licon': 'black!70', 'li1': 'violet!45', 'mcon': 'black!80', 'met1': 'blue!40',
       'via': 'black!80', 'met2': 'teal!45', 'via2': 'black!80', 'met3': 'orange!55', 'diff': 'green!45',
       'nsdm': 'green!15', 'gates': 'red!85!black'}
ORDER = ['nsdm', 'diff', 'poly', 'gates', 'li1', 'licon', 'met1', 'mcon', 'met2', 'via', 'met3', 'via2']


def kv(line):
    return {k: v for k, v in re.findall(r'(\w+)=\s*(\S+)', line)}


def parse():
    runs, cur, phase = {}, None, None
    for line in open(os.path.join(DATA, 'antenna_lines.log')):
        if line.startswith('ANTENNA line='):
            cur = {'check': {}, 'after1': {}, 'stages': {}, 'zhong': [], 'rank': {'check': [], 'after1': []}}
            runs[RUNS[len(runs)]] = cur
            continue
        if cur is None:
            continue
        d = kv(line)
        if line.startswith('ANTENNA recipe icp'):
            cur['recipe'] = d
        elif line.startswith('ANTENNA pidparams'):
            cur['pid'] = d
        elif line.startswith('ANTENNA calibration'):
            cur['cal'] = d
        elif line.startswith('ANTENNA zhong sample'):
            cur['zhong'].append(d)
        elif line.startswith('ANTENNA zhong fit'):
            cur['fit'] = d
        elif line.startswith('ANTENNA recipe blanket'):
            cur['blanket'] = d
        elif re.match(r'ANTENNA (check|after1) damage', line):
            ph = line.split()[1]
            cur[ph][int(d['net'])] = d
        elif re.match(r'ANTENNA check net=\d+ stage', line):
            cur['stages'].setdefault(int(d['net']), []).append(d)
        elif re.match(r'ANTENNA (check|after1) rank=', line):
            cur['rank'][line.split()[1]].append(d)
        elif re.match(r'ANTENNA (check|after1) summary', line):
            cur['summary_' + line.split()[1]] = d
        elif line.startswith('ANTENNA result'):
            cur['result'] = d
    return runs


def f(x, nd=4):
    return '%.*g' % (nd, float(x))


def sci(x, nd=3):
    m, e = ('%.*e' % (nd - 1, float(x))).split('e')
    return '$%s\\times10^{%d}$' % (m, int(e))


# ------------------------------------------------------------------ tables
def tables(runs):
    r0 = runs['R0']
    rows = []
    for net in sorted(r0['check']):
        c = CASE[net]
        st = r0['stages'].get(net, [])
        worst = max(st, key=lambda s: float(s['ratio']) / float(s['limit'])) if st else None
        dmg, aft = r0['check'][net], r0['after1'][net]
        rows.append('%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\' % (
            c, DESC[c], worst['stage'], f(worst['ratio'], 7), f(worst['limit'], 5),
            '\\textbf{viol.}' if worst['status'] == 'VIOLATION' else 'ok',
            f(dmg['D'], 3) + (' $\\star$' if float(dmg['D']) > 1 else ''), f(dmg['dVth_mV'], 3), f(aft['D'], 3)))
    with open(os.path.join(GEN, 'tab_cases.tex'), 'w') as o:
        o.write('\\begin{tabular}{llllrrlrrr}\n'.replace('llllrrlrrr', 'llrrrlrrr' if False else 'lllrrlrrr'))
        o.write('\\toprule\ncase & antenna & stage & ratio & limit & rule & $D$ & $\\Delta V_{th}$ (mV) & $D$ after \\\\\n\\midrule\n')
        o.write('\n'.join(rows) + '\n\\bottomrule\n\\end{tabular}\n')
    # stage table of case A
    with open(os.path.join(GEN, 'tab_stagesA.tex'), 'w') as o:
        o.write('\\begin{tabular}{llrrrlrr}\n\\toprule\nstage & kind & area ($\\mu$m$^2$) & ratio & limit & status & '
                '$V$ (V) & $Q$ (C/cm$^2$) \\\\\n\\midrule\n')
        for s in r0['stages'][1]:
            o.write('%s & %s & %s & %s & %s & %s & %s & %s \\\\\n' % (s['stage'], s['kind'], f(s['area_um2'], 6),
                    f(s['ratio'], 6), f(s['limit'], 4), s['status'].replace('VIOLATION', '\\textbf{VIOLATION}'),
                    f(s['V_edge'], 5), sci(s['Q_edge'])))
        o.write('\\bottomrule\n\\end{tabular}\n')
    # Zhong fit
    with open(os.path.join(GEN, 'tab_zhong.tex'), 'w') as o:
        o.write('\\begin{tabular}{rrrrrrrrr}\n\\toprule\nsample & bias (W) & $V_{dc}$ (V) & $E_i$ (eV) & '
                '$D_{it}$ model & $D_{it}$ meas. & $\\delta V_{fb}$ model & $\\delta V_{fb}$ meas. & role \\\\\n\\midrule\n')
        for z in r0['zhong']:
            role = 'prediction' if z['sample'] == '4' else 'fit'
            o.write('\\#%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n' % (z['sample'], f(z['bias_W']), f(z['vdc']),
                    f(z['Eion'], 4), sci(z['dit_model']), sci(z['dit_meas']), f(z['dvfb_model'], 4),
                    f(z['dvfb_meas'], 4), role))
        o.write('\\bottomrule\n\\end{tabular}\n')
    # rule vs physics rank
    with open(os.path.join(GEN, 'tab_rank.tex'), 'w') as o:
        o.write('\\begin{tabular}{rlrll}\n\\toprule\nrank & case & $D$ (edge) & damaged & rule \\\\\n\\midrule\n')
        for r in r0['rank']['check']:
            o.write('%s & %s & %s & %s & %s \\\\\n' % (r['rank'], CASE[int(r['net'])], f(r['D'], 4),
                    'yes' if r['damaged'] == 'T' else 'no', 'violation' if r['rule_violation'] == 'T' else 'ok'))
        o.write('\\bottomrule\n\\end{tabular}\n')
    # repair edits
    ed = [l.strip().split(',') for l in open(os.path.join(DATA, 'R0_repair.csv')) if not l.startswith('#')]
    with open(os.path.join(GEN, 'tab_repair.tex'), 'w') as o:
        o.write('\\begin{tabular}{llrrrr}\n\\toprule\nop & layer & $x_1$ & $y_1$ & $x_2$ & $y_2$ \\\\\n\\midrule\n')
        for e in ed:
            o.write('%s & %s & %s & %s & %s & %s \\\\\n' % tuple(e))
        o.write('\\bottomrule\n\\end{tabular}\n')
    # bias table
    with open(os.path.join(GEN, 'tab_bias.tex'), 'w') as o:
        o.write('\\begin{tabular}{rrrrrrr}\n\\toprule\nbias (W) & $V_{dc}$ (V) & $E_i$ (eV) & $f_e$ & $D$(A) & $D$(C) & '
                'damaged nets \\\\\n\\midrule\n')
        for rn in ('R0', 'B10', 'B15', 'B35'):
            r = runs[rn]
            o.write('%d & %s & %s & %s & %s & %s & %s \\\\\n' % (BIAS[rn], f(r['recipe']['vdc_V']), f(r['recipe']['Eion_eV'], 4),
                    f(r['recipe']['f_e'], 3), f(r['check'][1]['D'], 4), f(r['check'][3]['D'], 4),
                    r['summary_check']['damaged_nets']))
        o.write('\\bottomrule\n\\end{tabular}\n')
    res = r0['result']
    nums = dict(vref=r0['pid']['vref'], qcrit=f(r0['cal']['qcrit_C_cm2'], 4), ji=f(r0['recipe']['Ji_A_m2'], 4),
                jcref=f(r0['pid']['jc_ref'], 5), jph=f(r0['pid']['jph'], 4), vp=r0['recipe']['Vp_V'],
                tdit=f(r0['fit']['T_dit_eV'], 4), tvfb=f(r0['fit']['T_vfb_eV'], 4), eth=f(r0['fit']['E_th_eV'], 4),
                maxDb=f(res['maxD_before'], 4), maxDa=f(res['maxD_after'], 4), vbefore=res['violations_before'],
                vafter=res['violations_after'], dbefore=res['damaged_before'], tsolve=res['time'],
                DA=f(r0['check'][1]['D'], 4), DC=f(r0['check'][3]['D'], 4), DJ=f(r0['check'][11]['D'], 3),
                agree=r0['summary_check']['agree'])
    with open(os.path.join(GEN, 'numbers.tex'), 'w') as o:
        for k, v in nums.items():
            o.write('\\newcommand{\\an%s}{%s}\n' % (re.sub(r'\d', '', k) if k == 'maxDb' else k, v))
    return nums


# ------------------------------------------------------------------ plain TikZ plots
def plot(name, series, xr, yr, xl, yl, logy=False, w=8.5, h=5.0, xt=(), yt=(), leg='nw', extra=()):
    ty = (lambda v: math.log10(v)) if logy else (lambda v: v)
    X = lambda v: (v - xr[0]) / (xr[1] - xr[0]) * w                       # noqa: E731
    Y = lambda v: (ty(v) - ty(yr[0])) / (ty(yr[1]) - ty(yr[0])) * h       # noqa: E731
    o = ['\\begin{tikzpicture}[font=\\scriptsize]']
    for v, t in xt:
        o.append('\\draw[black!12] (%.3f,0) -- (%.3f,%.3f); \\draw (%.3f,0) -- ++(0,-0.08) node[below] {%s};'
                 % (X(v), X(v), h, X(v), t))
    for v, t in yt:
        o.append('\\draw[black!12] (0,%.3f) -- (%.3f,%.3f); \\draw (0,%.3f) -- ++(-0.08,0) node[left] {%s};'
                 % (Y(v), w, Y(v), Y(v), t))
    o.append('\\draw (0,0) rectangle (%.3f,%.3f);' % (w, h))
    o.append('\\node[below=0.45cm] at (%.3f,0) {%s};' % (w / 2, xl))
    o.append('\\node[rotate=90] at (-1.25,%.3f) {%s};' % (h / 2, yl))
    o.append('\\begin{scope}\\clip (0,0) rectangle (%.3f,%.3f);' % (w, h))
    for e in extra:
        o.append(e(X, Y))
    for lab, pts, sty, mk in series:
        o.append('\\draw[%s] %s;' % (sty, ' -- '.join('(%.4f,%.4f)' % (X(x), Y(y)) for x, y in pts)))
        if mk:
            o += ['\\node[%s,inner sep=1.4pt] at (%.4f,%.4f) {};' % (mk, X(x), Y(y)) for x, y in pts]
    o.append('\\end{scope}')
    lab_ = [s for s in series if s[0]]
    lx, ly = (w + 0.3, h - 0.2) if leg == 'out' else (0.25, h - 0.3) if leg == 'nw' else ((w - 4.6, h - 0.3) if leg == 'ne' else (w - 4.6, 0.3 + 0.38 * (len(lab_) - 1)))
    for k, (lab, pts, sty, mk) in enumerate(lab_):
        yy = ly - 0.38 * k
        o.append('\\draw[%s] (%.3f,%.3f) -- ++(0.6,0);' % (sty, lx, yy))
        if mk:
            o.append('\\node[%s,inner sep=1.4pt] at (%.3f,%.3f) {};' % (mk, lx + 0.3, yy))
        o.append('\\node[anchor=west,fill=white,inner sep=1pt] at (%.3f,%.3f) {%s};' % (lx + 0.7, yy, lab))
    o.append('\\end{tikzpicture}')
    open(os.path.join(GEN, name), 'w').write('\n'.join(o) + '\n')


def wafer_csv(name):
    return [(float(r['r_over_R']), float(r['max_D'])) for r in csv.DictReader(open(os.path.join(DATA, name)))]


def plots(runs):
    unit = lambda X, Y: '\\draw[red!60!black,densely dashed] (0,%.3f) -- (20,%.3f) node[pos=0.02,above right,red!60!black] {$D=1$ (damage)};' % (Y(1), Y(1))  # noqa: E731
    plot('fig_wafer.tex', [
        ('reference recipe (0 W), before repair', wafer_csv('R0_wafer.csv'), 'thick,red!70!black', 'circle,fill=red!70!black'),
        ('after repair', wafer_csv('R0_wafer_repaired.csv'), 'thick,green!50!black', 'rectangle,fill=green!50!black'),
        ('rf bias 35 W', wafer_csv('B35_wafer.csv'), 'thick,blue!70!black', 'diamond,fill=blue!70!black'),
        ('uniform plasma (imbalance 0.05)', wafer_csv('U_wafer.csv'), 'thick,dashed,black!60', None)],
        (0, 1), (0.1, 10), '$r/R$ (wafer radius)', 'worst damage index $D$', logy=True, w=6.6,
        xt=[(x, '%g' % x) for x in (0, 0.25, 0.5, 0.75, 1)], yt=[(y, '%g' % y) for y in (0.1, 0.3, 1, 3, 10)],
        leg='out', extra=[unit])
    pts = lambda net: [(BIAS[r], float(runs[r]['check'][net]['D'])) for r in ('R0', 'B10', 'B15', 'B35')]  # noqa: E731
    plot('fig_bias.tex', [
        ('case C (met2, ratio 2295)', pts(3), 'thick,red!70!black', 'circle,fill=red!70!black'),
        ('case A (met1, ratio 580)', pts(1), 'thick,blue!70!black', 'rectangle,fill=blue!70!black'),
        ('case G (two gates, ratio 294)', pts(7), 'thick,black!60', 'diamond,fill=black!60')],
        (0, 36), (0.1, 10), 'rf bias power (W) at ICP 800 W', 'damage index $D$ (wafer edge)', logy=True, w=6.6,
        xt=[(x, '%g' % x) for x in (0, 10, 15, 35)], yt=[(y, '%g' % y) for y in (0.1, 0.3, 1, 3, 10)], leg='out',
        extra=[unit])
    # charging balance: source = R J_c (1 - exp((V - Voc)/Te)), sink = J_FN(V/tox)  (per unit gate area, A/m^2)
    pid = runs['R0']['pid']
    jc, voc, te = float(pid['jc_ref']), float(pid['voc']), float(pid['te'])
    A, B, tox = 1.25e-6, 2.33e10, 4.1e-9
    jfn = lambda V: A * (V / tox) ** 2 * math.exp(-B / (V / tox)) if V > 0 else 1e-30  # noqa: E731
    Vs = [3.0 + 0.02 * k for k in range(0, 351)]
    ser = []
    for R, sty in ((50, 'black!45'), (400, 'blue!70!black,thick'), (580.34, 'orange!80!black,thick'),
                   (2294.6, 'red!70!black,thick')):
        ser.append(('antenna ratio %g' % R, [(v, max(R * jc * (1 - math.exp((v - voc) / te)), 1e-3)) for v in Vs if v < 9.99], sty, None))
    ser.append(('Fowler--Nordheim, 4.1\\,nm', [(v, max(jfn(v), 1e-3)) for v in Vs], 'thick,dashed,black', None))
    ser.append(('Fowler--Nordheim, 11.4\\,nm', [(v, max(A * (v / 11.4e-9) ** 2 * math.exp(-B * 11.4e-9 / v), 1e-3)) for v in Vs],
                'thick,dotted,black', None))

    def roots(X, Y):
        out = []
        for R, lab, anc in ((400, '$V_{ref}$', 'below right'), (580.34, 'A', 'right'), (2294.6, 'C', 'above left')):
            lo, hi = 3.0, 9.99
            for _ in range(80):
                m = (lo + hi) / 2
                if R * jc * (1 - math.exp((m - voc) / te)) - jfn(m) > 0:
                    lo = m
                else:
                    hi = m
            out.append('\\fill (%.3f,%.3f) circle (1.6pt) node[%s=1pt,font=\\tiny,fill=white,inner sep=0.5pt] {%s %.3f\\,V};' % (X(lo), Y(jfn(lo)), anc, lab, lo))
        return '\n'.join(out)
    plot('fig_balance.tex', ser, (3, 10), (1e-2, 1e4), 'node potential $V$ (V)', 'current per gate area (A/m$^2$)',
         logy=True, h=5.6, xt=[(x, '%d' % x) for x in range(3, 11)],
         yt=[(10.0 ** k, '$10^{%d}$' % k) for k in range(-2, 5)], leg='out', w=8.0, extra=[roots])


# ------------------------------------------------------------------ layout zooms from the test GDS shapes
def zoom(name, case, window, edits=None, scale=1.35):
    d = json.load(open(os.path.join(DATA, 'antenna_test.json')))[case]
    shapes = {k: [list(b) for b in v] for k, v in d.items() if isinstance(v, list) and k not in ('row',)}
    if edits:
        for op, lay, *c in edits:
            c = [float(x) for x in c]
            if op == 'del':
                shapes[lay] = [b for b in shapes.get(lay, []) if not all(abs(a - b_) < 1e-6 for a, b_ in zip(b, c))]
            else:
                shapes.setdefault(lay, []).append(c)
    x0, y0, x1, y1 = window
    s = scale
    o = ['\\begin{tikzpicture}[x=%.3fcm,y=%.3fcm]' % (s, s), '\\begin{scope}',
         '\\clip (%.3f,%.3f) rectangle (%.3f,%.3f);' % (x0, y0, x1, y1)]
    for lay in ORDER:
        for b in shapes.get(lay, []):
            sty = 'fill=%s,draw=%s,line width=0.3pt' % (COL[lay], COL[lay].split('!')[0] + '!70!black')
            if lay in ('licon', 'mcon', 'via', 'via2'):
                sty = 'pattern=crosshatch,pattern color=black!80,draw=black'
            if lay == 'gates':
                sty = 'pattern=north east lines,pattern color=red!80!black,draw=red!80!black'
            if lay in ('met1', 'met2', 'met3'):
                sty += ',fill opacity=0.65'
            o.append('\\path[%s] (%.4f,%.4f) rectangle (%.4f,%.4f);' % (sty, b[0], b[1], b[2], b[3]))
    o.append('\\end{scope}')
    o.append('\\draw[black!50] (%.3f,%.3f) rectangle (%.3f,%.3f);' % (x0, y0, x1, y1))
    o.append('\\draw[|-|] (%.3f,%.3f) -- node[below,font=\\tiny] {1\\,$\\mu$m} ++(1,0);' % (x0 + 0.2, y0 - 0.25))
    o.append('\\end{tikzpicture}')
    open(os.path.join(GEN, name), 'w').write('\n'.join(o) + '\n')


def zooms():
    ed = [l.strip().split(',') for l in open(os.path.join(DATA, 'R0_repair.csv')) if not l.startswith('#')]
    zoom('zoom_A.tex', 'A', (-1.4, -0.5, 4.2, 2.0), scale=1.35)
    zoom('zoom_A_rep.tex', 'A', (-1.4, -0.5, 4.2, 2.0), [e for e in ed if 0 <= float(e[3]) < 13], scale=1.35)
    zoom('zoom_C.tex', 'C', (-0.6, 27.6, 4.2, 30.0), scale=1.35)
    zoom('zoom_C_rep.tex', 'C', (-0.6, 27.6, 4.2, 30.0), [e for e in ed if 27 < float(e[3]) < 31], scale=1.35)
    zoom('zoom_E.tex', 'E', (-0.6, 55.6, 4.2, 58.0), scale=1.35)
    zoom('zoom_E_rep.tex', 'E', (-0.6, 55.6, 4.2, 58.0), [e for e in ed if 55 < float(e[3]) < 59], scale=1.35)


def main():
    os.makedirs(GEN, exist_ok=True)
    runs = parse()
    nums = tables(runs)
    plots(runs)
    zooms()
    print('gen/ written:', ' '.join('%s=%s' % kv for kv in nums.items()))


if __name__ == '__main__':
    main()
