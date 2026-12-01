#!/usr/bin/env python3
"""Figures for the any-angle engine guide: Boolean operations on rotated geometry, drawn from
the engine's own intermediate data (src/TRAPFIG.exe dumps edges, snap-rounded fragments and the
canonical result trapezoids of TrapMergeModule). Nothing here re-implements the algorithm except
the scan-line illustration (winding prefix sums at one row) and the exact area check.

  make_figs.py [--exe src/TRAPFIG.exe] [--out docs/anyangle/figs] [--real SDT16S_R015.oas]

Writes fig_aa_*.pdf (vector) and prints the exact areas used in the captions.
"""
import argparse, math, os, subprocess, sys
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly, Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FuncFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
CA, CB = '#1f5fbf', '#e07b00'           # operand A (blue), operand B (orange)
OPS = ['OR', 'AND', 'NOT', 'XOR', 'BNOTA']
OPLABEL = {'OR': r'$A \cup B$ (OR)', 'AND': r'$A \cap B$ (AND)', 'NOT': r'$A \setminus B$ (NOT)',
           'XOR': r'$A \oplus B$ (XOR)', 'BNOTA': r'$B \setminus A$ (BNOTA)'}
TRAPC = ['#8dd3c7', '#fdb462', '#bebada', '#fb8072', '#80b1d3', '#b3de69', '#fccde5', '#ffffb3',
         '#bc80bd', '#ccebc5', '#ffed6f', '#d9d9d9']
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 9, 'font.family': 'serif',
                     'pdf.fonttype': 42, 'axes.linewidth': 0.6})


# ------------------------------------------------------------------ geometry and engine I/O
def rot(poly, deg, ox, oy):
    """Rotate integer polygon by deg about (0, 0), translate, round once (like ARRAY ... ROT)."""
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return [(round(x * c - y * s + ox), round(x * s + y * c + oy)) for x, y in poly]


def scene(theta_a=15, theta_b=30):
    """A: an L-shaped wire at theta_a; B: two crossing bars (self-overlapping operand) at theta_b."""
    L = [(0, 0), (34, 0), (34, 10), (10, 10), (10, 30), (0, 30)]
    bar = [(-17, -4), (17, -4), (17, 4), (-17, 4)]
    A = [rot(L, theta_a, 10, 2)]
    B = [rot(bar, theta_b, 24, 20), rot(bar, theta_b + 90, 24, 20)]
    return A, B


def run_engine(exe, A, B, seam=0, tag='scene'):
    path = os.path.join(OUT, f'_{tag}.txt')
    with open(path, 'w') as f:
        for lay, polys in (('A', A), ('B', B)):
            for p in polys:
                f.write(f'P {lay} {len(p)}\n' + ''.join(f'{x} {y}\n' for x, y in p))
    out = subprocess.run([exe, path] + ([str(seam)] if seam else []), capture_output=True,
                         text=True, check=True).stdout
    os.remove(path)
    return parse(out)


def parse(txt):
    D = dict(PA={}, PB={}, E=[], F=[], T={o: [] for o in OPS}, S={o: [] for o in OPS}, STAT={})
    for ln in txt.splitlines():
        w = ln.split()
        if not w:
            continue
        if w[0] in ('PA', 'PB'):
            D[w[0]].setdefault(int(w[1]), []).append((int(w[2]), int(w[3])))
        elif w[0] in ('E', 'F'):
            D[w[0]].append(tuple(int(v) for v in w[1:7]))
        elif w[0] in ('T', 'S'):
            D[w[0]][w[1]].append(tuple(int(v) for v in w[2:12]))
        elif w[0] == 'STAT':
            D['STAT'][w[1]] = int(w[2])
    D['PA'] = list(D['PA'].values()); D['PB'] = list(D['PB'].values())
    return D


def side_x(ax, k, dx, dy, y1, y):
    """Exact x of a TrapSide (lattice line through (ax, y1-k), direction (dx, dy)) at row y."""
    return Fr(ax) + Fr((y - y1 + k) * dx, dy)


def corners(t):
    y1, y2, lax, lk, ldx, ldy, rax, rk, rdx, rdy = t
    return [(side_x(lax, lk, ldx, ldy, y1, y1), y1), (side_x(rax, rk, rdx, rdy, y1, y1), y1),
            (side_x(rax, rk, rdx, rdy, y1, y2), y2), (side_x(lax, lk, ldx, ldy, y1, y2), y2)]


def area2(traps):
    """Exact twice-area of a trapezoid list (integer for lattice-snapped results)."""
    a = Fr(0)
    for t in traps:
        (xl1, y1), (xr1, _), (xr2, y2), (xl2, _) = corners(t)
        a += ((xr1 - xl1) + (xr2 - xl2)) * (y2 - y1)
    return a


def shoelace2(p):
    return abs(sum(p[i][0] * p[(i + 1) % len(p)][1] - p[(i + 1) % len(p)][0] * p[i][1]
                   for i in range(len(p))))


# ------------------------------------------------------------------ drawing helpers
def lattice(ax, x0, x1, y0, y1, step=1, lw=0.25):
    for x in range(math.floor(x0), math.ceil(x1) + 1, step):
        ax.axvline(x, color='#000000', lw=lw, alpha=0.12, zorder=0)
    for y in range(math.floor(y0), math.ceil(y1) + 1, step):
        ax.axhline(y, color='#000000', lw=lw, alpha=0.12, zorder=0)


def draw_polys(ax, polys, color, alpha=0.18, lw=1.0, label=None, hatch=None):
    for i, p in enumerate(polys):
        ax.add_patch(MPoly(p, closed=True, fc=color, ec=color, alpha=alpha, lw=0, hatch=hatch))
        ax.add_patch(MPoly(p, closed=True, fill=False, ec=color, lw=lw,
                           label=label if i == 0 else None))


def draw_traps(ax, traps, outline='#202020', lw=0.6, alpha=0.9, number=False, colors=TRAPC):
    for i, t in enumerate(traps):
        c = [(float(x), float(y)) for x, y in corners(t)]
        ax.add_patch(MPoly(c, closed=True, fc=colors[i % len(colors)], ec=outline, lw=lw, alpha=alpha))
        if number:
            cx = sum(p[0] for p in c) / 4; cy = sum(p[1] for p in c) / 4
            ax.text(cx, cy, str(i + 1), ha='center', va='center', fontsize=5.5, color='#202020')


def frame(ax, D, pad=2):
    xs = [x for p in D['PA'] + D['PB'] for x, _ in p]; ys = [y for p in D['PA'] + D['PB'] for _, y in p]
    ax.set_xlim(min(xs) - pad, max(xs) + pad); ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_aspect('equal'); ax.tick_params(labelsize=6, length=2)
    return min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad


def save(fig, name):
    p = os.path.join(OUT, name)
    fig.savefig(p, bbox_inches='tight', pad_inches=0.02)
    plt.close(fig)
    print('wrote', p)


# ------------------------------------------------------------------ figures
def fig_input(D):
    """Inputs and the oriented edges with their winding contributions (stage 1)."""
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.4))
    ax = axs[0]
    x0, x1, y0, y1 = frame(ax, D)
    lattice(ax, x0, x1, y0, y1, step=2)
    draw_polys(ax, D['PA'], CA, label=r'operand $A$ (L-wire, $15^\circ$)')
    draw_polys(ax, D['PB'], CB, label=r'operand $B$ (two bars, $30^\circ$/$120^\circ$)')
    for p, c in [(q, CA) for q in D['PA']] + [(q, CB) for q in D['PB']]:
        ax.plot(*zip(*p), 'o', ms=2.2, color=c)
    ax.legend(loc='upper left', fontsize=6, frameon=True)
    ax.set_title('(a) rotated polygons, integer vertices', fontsize=8)
    ax = axs[1]
    frame(ax, D); lattice(ax, x0, x1, y0, y1, step=2)
    for x1e, y1e, x2e, y2e, wa, wb in D['E']:
        c = CA if wa != 0 else CB
        w = wa if wa != 0 else wb
        # edges are stored bottom-up; the arrow shows the polygon direction (ccw: region left)
        s, e = ((x1e, y1e), (x2e, y2e)) if w < 0 else ((x2e, y2e), (x1e, y1e))
        ax.annotate('', xy=e, xytext=s, arrowprops=dict(arrowstyle='-|>', color=c, lw=1.0,
                                                         mutation_scale=7))
        mx, my = (x1e + x2e) / 2, (y1e + y2e) / 2
        ax.text(mx, my, f'{w:+d}', fontsize=5.5, color=c, ha='center', va='center',
                bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.85))
    ax.set_title(r'(b) oriented edges with winding $w=\pm1$ of their operand', fontsize=8)
    fig.tight_layout()
    save(fig, 'fig_aa_input.pdf')


def crossings(E):
    """Exact proper crossings between input edges (for the snap-rounding illustration)."""
    out = []
    for i in range(len(E)):
        for j in range(i + 1, len(E)):
            (ax1, ay1, ax2, ay2), (bx1, by1, bx2, by2) = E[i][:4], E[j][:4]
            d = (ax2 - ax1) * (by2 - by1) - (ay2 - ay1) * (bx2 - bx1)
            if d == 0:
                continue
            t = Fr((bx1 - ax1) * (by2 - by1) - (by1 - ay1) * (bx2 - bx1), d)
            u = Fr((bx1 - ax1) * (ay2 - ay1) - (by1 - ay1) * (ax2 - ax1), d)
            if 0 < t < 1 and 0 < u < 1:
                out.append((ax1 + t * (ax2 - ax1), ay1 + t * (ay2 - ay1)))
    return out


def fig_snap(D):
    """Hobby snap rounding: hot pixels at crossings and vertices, fragments through centres."""
    X = crossings(D['E'])
    verts = {(x, y) for p in D['PA'] + D['PB'] for x, y in p}
    hot = {(math.floor(x + Fr(1, 2)), math.floor(y + Fr(1, 2))) for x, y in X}
    # zoom on the densest crossing cluster
    cx = sorted(X, key=lambda q: -sum(1 for r in X if abs(r[0] - q[0]) + abs(r[1] - q[1]) < 8))[0]
    zx0, zx1, zy0, zy1 = float(cx[0]) - 5.5, float(cx[0]) + 5.5, float(cx[1]) - 3.5, float(cx[1]) + 3.5
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.3))
    for k, ax in enumerate(axs):
        ax.set_xlim(zx0, zx1); ax.set_ylim(zy0, zy1); ax.set_aspect('equal')
        ax.tick_params(labelsize=6, length=2)
        lattice(ax, zx0, zx1, zy0, zy1, lw=0.4)
        for (hx, hy) in hot | verts:
            if zx0 - 1 < hx < zx1 + 1 and zy0 - 1 < hy < zy1 + 1:
                isv = (hx, hy) in verts
                ax.add_patch(Rectangle((hx - 0.5, hy - 0.5), 1, 1, fc='#d62728' if not isv else '#7f7f7f',
                                       alpha=0.22, ec='#d62728' if not isv else '#7f7f7f', lw=0.6))
    ax = axs[0]
    for x1e, y1e, x2e, y2e, wa, wb in D['E']:
        ax.plot([x1e, x2e], [y1e, y2e], color=CA if wa else CB, lw=1.2)
    for x, y in X:
        ax.plot(float(x), float(y), 'x', color='#d62728', ms=5, mew=1.2)
    ax.set_title('(a) input edges; exact crossings (×) are rational.\n'
                 'Hot pixel: unit square around the rounded crossing', fontsize=7.5)
    ax = axs[1]
    for x1e, y1e, x2e, y2e, wa, wb in D['E']:
        ax.plot([x1e, x2e], [y1e, y2e], color='#999999', lw=0.6, ls=(0, (2, 2)))
    for x1f, y1f, x2f, y2f, wa, wb in D['F']:
        ax.plot([x1f, x2f], [y1f, y2f], color=CA if wa else CB, lw=1.4, solid_capstyle='round')
        ax.plot([x1f, x2f], [y1f, y2f], 'o', color='#202020', ms=1.8)
    ax.set_title('(b) snap-rounded fragments: an edge meeting a hot\n'
                 'pixel is bent through its centre (an integer point)', fontsize=7.5)
    fig.legend(handles=[Rectangle((0, 0), 1, 1, fc='#d62728', alpha=0.3, label='hot pixel (crossing)'),
                        Rectangle((0, 0), 1, 1, fc='#7f7f7f', alpha=0.3, label='hot pixel (input vertex)'),
                        Line2D([], [], color='#999999', ls=(0, (2, 2)), label='original edge'),
                        Line2D([], [], color='#202020', marker='o', ls='', ms=2, label='fragment end (integer)')],
               loc='lower center', ncol=4, fontsize=6, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    save(fig, 'fig_aa_snap.pdf')
    return len(X), len(hot)


def inside(op, wa, wb):
    return {'OR': wa != 0 or wb != 0, 'AND': wa != 0 and wb != 0, 'NOT': wa != 0 and wb == 0,
            'XOR': (wa != 0) != (wb != 0), 'BNOTA': wb != 0 and wa == 0}[op]


def fig_sweep(D):
    """Scan line at one row: active fragments in x order, winding prefix sums, inside intervals."""
    F = [f for f in D['F'] if f[1] != f[3]]
    rows = sorted({f[1] for f in D['F']} | {f[3] for f in D['F']})
    # the row with the most active fragments, half a unit above an event row
    best = max(rows[:-1], key=lambda y: sum(1 for f in F if f[1] <= y < f[3]))
    ys = best + 0.5
    act = []
    for x1f, y1f, x2f, y2f, wa, wb in F:
        if y1f <= ys <= y2f:
            act.append((x1f + (ys - y1f) * (x2f - x1f) / (y2f - y1f), wa, wb))
    act.sort()
    fig = plt.figure(figsize=(7.0, 4.6))
    ax = fig.add_axes([0.06, 0.36, 0.9, 0.6])
    x0, x1, y0, y1 = frame(ax, D)
    for y in rows:
        ax.axhline(y, color='#555555', lw=0.3, alpha=0.35, ls=(0, (1, 2)), zorder=0)
    for x1f, y1f, x2f, y2f, wa, wb in D['F']:
        ax.plot([x1f, x2f], [y1f, y2f], color=CA if wa else (CB if wb else '#555555'), lw=1.1)
    ax.axhline(ys, color='#2ca02c', lw=1.4)
    for x, wa, wb in act:
        ax.plot(x, ys, 'o', color='#2ca02c', ms=3)
    ax.text(x1 - 0.5, ys + 0.6, f'scan row y = {ys}', color='#2ca02c', ha='right', fontsize=7)
    ax.set_title('Sweep: event rows (dotted) are fragment end rows; between two event rows the\n'
                 'x order of the active fragments is fixed, so each row interval is one set of trapezoids',
                 fontsize=7.5)
    for x, wa, wb in act:
        ax.text(x, ys - 1.1, f'{wa:+d}' if wa else f'{wb:+d}', color=CA if wa else CB, fontsize=5.5,
                ha='center', va='top')
    # winding pair in each gap + inside intervals per predicate
    fig.canvas.draw()
    pos = ax.get_position()
    bx = fig.add_axes([pos.x0, 0.04, pos.width, 0.28])
    bx.set_xlim(ax.get_xlim())
    bx.set_ylim(-0.5, 6.2); bx.set_yticks([]); bx.tick_params(labelsize=6, length=2)
    for s in ('left', 'right', 'top'):
        bx.spines[s].set_visible(False)
    WA = WB = 0
    xs = [a[0] for a in act]
    for i, (x, wa, wb) in enumerate(act):
        WA += wa; WB += wb
        bx.axvline(x, color='#2ca02c', lw=0.5, alpha=0.6)
        if i + 1 < len(act):
            xm = (x + act[i + 1][0]) / 2
            bx.text(xm, 5.6, f'({WA},{WB})', ha='center', fontsize=5.5, rotation=90 if
                    act[i + 1][0] - x < 2.2 else 0)
            for r, op in enumerate(OPS):
                if inside(op, WA, WB):
                    bx.add_patch(Rectangle((x, 3.9 - r * 0.95), act[i + 1][0] - x, 0.7,
                                           fc=TRAPC[r], ec='#202020', lw=0.4))
    for r, op in enumerate(OPS):
        bx.text(x0 + 0.3, 4.25 - r * 0.95, op, fontsize=6, va='center')
    bx.text(x0 + 0.3, 5.6, r'$(W_A, W_B)$', fontsize=6)
    bx.set_xlabel(f'x along the scan row y = {ys}: prefix winding sums and the inside intervals of each predicate',
                  fontsize=6.5)
    save(fig, 'fig_aa_sweep.pdf')
    return ys, len(act)


def fig_results(D, title_suffix=''):
    """Canonical trapezoids of every Boolean operation (stage 4 output)."""
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 5.0))
    ax = axs[0][0]
    x0, x1, y0, y1 = frame(ax, D)
    draw_polys(ax, D['PA'], CA, alpha=0.25, label='A'); draw_polys(ax, D['PB'], CB, alpha=0.25, label='B')
    ax.legend(loc='upper left', fontsize=6)
    ax.set_title('inputs' + title_suffix)
    A2 = {}
    for k, op in enumerate(OPS):
        ax = axs[(k + 1) // 3][(k + 1) % 3]
        frame(ax, D)
        draw_traps(ax, D['T'][op], number=len(D['T'][op]) <= 40)
        for p in D['PA']:
            ax.add_patch(MPoly(p, closed=True, fill=False, ec=CA, lw=0.7, ls=(0, (3, 2)), zorder=5))
        for p in D['PB']:
            ax.add_patch(MPoly(p, closed=True, fill=False, ec=CB, lw=0.7, ls=(0, (3, 2)), zorder=5))
        A2[op] = area2(D['T'][op])
        ax.set_title(f"{OPLABEL[op]}: {len(D['T'][op])} traps, 2A={A2[op]}", fontsize=7.5)
    fig.tight_layout()
    return fig, A2


def fig_anatomy(D):
    """One result trapezoid with its ten integers and both lattice lines."""
    def wid(q):
        c = corners(q)
        return min(c[1][0] - c[0][0], c[2][0] - c[3][0])
    pool = [q for op in OPS for q in D['T'][op]]
    cand = [q for q in pool if q[4] != 0 and q[8] != 0 and (q[3] > 0 or q[7] > 0)
            and q[5] > 1 and q[9] > 1] or pool
    t = max(cand, key=lambda q: min(q[1] - q[0], wid(q)))
    y1, y2, lax, lk, ldx, ldy, rax, rk, rdx, rdy = t
    c = corners(t)
    fig = plt.figure(figsize=(7.0, 3.6))
    ax = fig.add_axes([0.05, 0.08, 0.55, 0.84])
    ya_min = min(y1 - lk, y1 - rk)
    xs = [float(p[0]) for p in c] + [lax, rax]
    ax.set_xlim(min(xs) - 2, max(xs) + 2); ax.set_ylim(ya_min - 1.5, y2 + 1.5)
    ax.set_aspect('equal'); lattice(ax, *ax.get_xlim(), *ax.get_ylim(), lw=0.5)
    ax.tick_params(labelsize=6, length=2)
    ax.add_patch(MPoly([(float(x), float(y)) for x, y in c], closed=True, fc='#8dd3c7', ec='#202020',
                       lw=1.0, zorder=2))
    for yy, lab in ((y1, '$y_1$'), (y2, '$y_2$')):
        ax.axhline(yy, color='#404040', lw=0.6, ls=(0, (4, 2)))
        ax.text(ax.get_xlim()[0] + 0.2, yy + 0.15, lab, fontsize=7)
    for (axx, kk, dxx, dyy, col, nm) in ((lax, lk, ldx, ldy, CA, 'left side l'), (rax, rk, rdx, rdy, '#2ca02c', 'right side r')):
        ya = y1 - kk
        ax.plot([axx, axx + (y2 + 1 - ya) * dxx / dyy], [ya, y2 + 1], color=col, lw=1.0, ls='--', zorder=3)
        ax.plot(axx, ya, 's', color=col, ms=5, zorder=4)
        # the lattice points on the line inside the view
        for j in range(0, (y2 + 1 - ya) // dyy + 1):
            ax.plot(axx + j * dxx, ya + j * dyy, 'o', mfc='white', mec=col, ms=4, zorder=4)
    for x, y in c:
        ax.plot(float(x), float(y), 'o', color='#202020', ms=3, zorder=5)
    tx = fig.add_axes([0.62, 0.08, 0.37, 0.84]); tx.axis('off')
    def fx(v):
        return f'{v.numerator}/{v.denominator}' if v.denominator != 1 else f'{v.numerator}'
    tx.text(0, 1, 'Trapezoid record (ten int32, 40 bytes)\n'
            f'  y1 = {y1}   y2 = {y2}\n'
            f'  l  = (ax={lax}, k={lk}, dx={ldx}, dy={ldy})\n'
            f'  r  = (ax={rax}, k={rk}, dx={rdx}, dy={rdy})\n\n'
            'Side = lattice line through the anchor\n'
            '(ax, y1 - k) with primitive direction\n'
            '(dx, dy), dy > 0, 0 <= k < dy:\n'
            '  x(y) = ax + (y - y1 + k) dx / dy\n\n'
            f'anchors (squares): l ({lax}, {y1 - lk}), r ({rax}, {y1 - rk})\n'
            'circles: further lattice points\n\n'
            'exact corners:\n'
            f'  ({fx(c[0][0])}, {y1})  ({fx(c[1][0])}, {y1})\n'
            f'  ({fx(c[3][0])}, {y2})  ({fx(c[2][0])}, {y2})\n\n'
            '2A = (w(y1) + w(y2)) (y2 - y1)\n'
            f'   = {fx(area2([t]))} (exact)',
            fontsize=7, family='monospace', va='top')
    ax.set_title('One result trapezoid: integer rows, lattice-line sides, rational corners', fontsize=8)
    save(fig, 'fig_aa_anatomy.pdf')
    return t


def fig_seam(D, seam):
    """Seam rows (plan D3): every edge is split on y = kG, so bands can be computed independently."""
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.3))
    for ax, key, ttl in ((axs[0], 'T', '(a) one pass: canonical maximal trapezoids'),
                         (axs[1], 'S', f'(b) seam rows every G={seam}: trapezoids cut at y=kG')):
        x0, x1, y0, y1 = frame(ax, D)
        draw_polys(ax, D['PA'], CA, alpha=0.0, lw=0.4); draw_polys(ax, D['PB'], CB, alpha=0.0, lw=0.4)
        draw_traps(ax, D[key]['XOR'])
        if key == 'S':
            for k in range(math.floor(y0 / seam), math.ceil(y1 / seam) + 1):
                ax.axhline(k * seam, color='#d62728', lw=0.9, ls='--')
        ax.set_title(ttl + f"\nXOR: {len(D[key]['XOR'])} traps, 2A={area2(D[key]['XOR'])}", fontsize=7.5)
    fig.tight_layout()
    save(fig, 'fig_aa_seam.pdf')


def fig_angles(exe):
    """The same pair of shapes at several rotation angles: AND and XOR trapezoids."""
    angs = [(0, 0), (15, 30), (30, 75), (37, 53), (45, 45), (60, 105)]
    fig, axs = plt.subplots(2, 6, figsize=(7.2, 3.0))
    rows = []
    for j, (ta, tb) in enumerate(angs):
        D = run_engine(exe, *scene(ta, tb), tag=f'ang{j}')
        for i, op in enumerate(('AND', 'XOR')):
            ax = axs[i][j]
            frame(ax, D); ax.set_xticks([]); ax.set_yticks([])
            draw_polys(ax, D['PA'], CA, alpha=0.0, lw=0.35); draw_polys(ax, D['PB'], CB, alpha=0.0, lw=0.35)
            draw_traps(ax, D['T'][op], lw=0.35)
            ax.set_title(f'{op} {ta}°/{tb}°\n{len(D["T"][op])} traps', fontsize=6)
        a = {op: area2(D['T'][op]) for op in OPS}
        rows.append((ta, tb, a, a['OR'] == a['AND'] + a['NOT'] + a['BNOTA'] and a['XOR'] == a['NOT'] + a['BNOTA']))
    fig.tight_layout(pad=0.3)
    save(fig, 'fig_aa_angles.pdf')
    return rows


def fig_real(exe, cases):
    """Real rotated layout windows (SKY130 SDT16S at 15 and 30 degrees): inputs, AND, XOR."""
    fig, axs = plt.subplots(len(cases), 3, figsize=(7.0, 2.5 * len(cases)))
    res = []
    for r, (oas, win, la, lb, name) in enumerate(cases):
        out = subprocess.run([exe, oas, la, lb] + [str(v) for v in win], capture_output=True, text=True,
                             check=True).stdout
        D = parse(out)
        for ax, what in zip(axs[r], ('in', 'AND', 'XOR')):
            ax.set_xlim(win[0], win[2]); ax.set_ylim(win[1], win[3]); ax.set_aspect('equal')
            ax.tick_params(labelsize=5, length=2)
            ax.xaxis.set_major_locator(MaxNLocator(4)); ax.yaxis.set_major_locator(MaxNLocator(4))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v / 1000:g}'))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v / 1000:g}'))
            ax.set_xlabel('x (µm)', fontsize=5.5, labelpad=1)
            if what == 'in':
                draw_polys(ax, D['PA'], CA, alpha=0.3, lw=0.4, label=f'A = {la}')
                draw_polys(ax, D['PB'], CB, alpha=0.3, lw=0.4, label=f'B = {lb}')
                ax.legend(loc='upper right', fontsize=5.5)
                ax.set_title(f'{name}: inputs', fontsize=7)
            else:
                draw_traps(ax, D['T'][what], lw=0.25)
                for p in D['PA']:
                    ax.add_patch(MPoly(p, closed=True, fill=False, ec=CA, lw=0.3, zorder=5))
                for p in D['PB']:
                    ax.add_patch(MPoly(p, closed=True, fill=False, ec=CB, lw=0.3, zorder=5))
                ax.set_title(f'{name}: {what}, {len(D["T"][what])} trapezoids', fontsize=7)
        res.append((name, {op: (len(D['T'][op]), area2(D['T'][op])) for op in OPS}))
    fig.tight_layout()
    save(fig, 'fig_aa_real.pdf')
    return res


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--exe', default=os.path.join(ROOT, 'src', 'TRAPFIG.exe'))
    ap.add_argument('--out', default=HERE)
    ap.add_argument('--real', default='/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/ROTATION/SDT16S_R%03d.oas',
                    help='rotated design pattern (angle substituted)')
    ap.add_argument('--real-window', default='-86000,733000,-78000,740000', help='x0,y0,x1,y1 (dbu)')
    a = ap.parse_args()
    OUT = a.out
    seam = 8
    D = run_engine(a.exe, *scene(), seam=seam)
    print('STAT', D['STAT'])
    fig_input(D)
    nx, nh = fig_snap(D)
    ys, nact = fig_sweep(D)
    fig, A2 = fig_results(D)
    save(fig, 'fig_aa_results.pdf')
    t = fig_anatomy(D)
    fig_seam(D, seam)
    sa = sum(shoelace2(p) for p in D['PA'])
    print(f'exact 2A: {A2}; A alone (shoelace) 2A={sa}; crossings={nx} hot={nh} scan y={ys} active={nact}')
    print('identities OR=AND+NOT+BNOTA:', A2['OR'] == A2['AND'] + A2['NOT'] + A2['BNOTA'],
          ' XOR=NOT+BNOTA:', A2['XOR'] == A2['NOT'] + A2['BNOTA'])
    print('anatomy trapezoid:', t)
    for ta, tb, ar, ok in fig_angles(a.exe):
        print(f'angles {ta}/{tb}: AND 2A={ar["AND"]} XOR 2A={ar["XOR"]} identities {"PASS" if ok else "FAIL"}')
    win = [int(v) for v in a.real_window.split(',')]
    cases = [(a.real % g, win, '65/20', '66/20', f'SDT16S {g} deg') for g in (15, 30) if os.path.exists(a.real % g)]
    if cases:
        for name, r in fig_real(a.exe, cases):
            ok = r['OR'][1] == r['AND'][1] + r['NOT'][1] + r['BNOTA'][1] and r['XOR'][1] == r['NOT'][1] + r['BNOTA'][1]
            print('real', name, r, 'identities', 'PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
