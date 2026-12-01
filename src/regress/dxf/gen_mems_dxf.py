#!/usr/bin/env python3
# File   : gen_mems_dxf.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: MEMS-style curvilinear and all-angle DXF test cases with exact truth (dxfgen.py).
#          Units: micrometres ($INSUNITS = 13). Every DXF entity kind the reader supports is
#          used at least once: LINE, ARC, CIRCLE, ELLIPSE, LWPOLYLINE (bulge, width),
#          POLYLINE/VERTEX, SPLINE (rational, cubic), HATCH (polyline + edge paths), SOLID,
#          INSERT (rotation, scale, mirror, arrays, nesting) and the (0,0,-1) extrusion.
#
#   gen_mems_dxf.py OUTDIR
import math
import sys

from dxfgen import (Case, arc_piece, rounded_polygon, A_translate, A_rotate, A_scale, affine_mul,
                    xform_piece, IDENT)


def rect_pieces(x0, y0, x1, y1):
    P = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return [('line', P[i], P[(i + 1) % 4]) for i in range(4)]


def poly_pieces(P):
    return [('line', P[i], P[(i + 1) % len(P)]) for i in range(len(P))]


def comb_outline(x0, y0, spine_w, spine_h, nf, pitch, fw, fl, up=True):
    """Comb: a spine with nf fingers whose tips are semicircles (bulge arcs), one CCW loop."""
    s = 1 if up else -1
    ytop = y0 + spine_h if up else y0
    ybot = y0 if up else y0 + spine_h
    pieces = []
    if up:
        pieces.append(('line', (x0, y0), (x0 + spine_w, y0)))
        pieces.append(('line', (x0 + spine_w, y0), (x0 + spine_w, ytop)))
        x = x0 + spine_w
        for k in range(nf - 1, -1, -1):
            xr = x0 + pitch / 2 + k * pitch + fw / 2
            xl = xr - fw
            pieces.append(('line', (x, ytop), (xr, ytop)))
            pieces.append(('line', (xr, ytop), (xr, ytop + fl)))
            pieces.append(arc_piece(((xl + xr) / 2, ytop + fl), fw / 2, 0, math.pi))
            pieces.append(('line', (xl, ytop + fl), (xl, ytop)))
            x = xl
        pieces.append(('line', (x, ytop), (x0, ytop)))
        pieces.append(('line', (x0, ytop), (x0, y0)))
    else:
        pieces.append(('line', (x0, ybot), (x0, y0)))
        x = x0
        for k in range(nf):
            xl = x0 + pitch + k * pitch - fw / 2
            xr = xl + fw
            pieces.append(('line', (x, y0), (xl, y0)))
            pieces.append(('line', (xl, y0), (xl, y0 - fl)))
            pieces.append(arc_piece(((xl + xr) / 2, y0 - fl), fw / 2, math.pi, 2 * math.pi))
            pieces.append(('line', (xr, y0 - fl), (xr, y0)))
            x = xr
        pieces.append(('line', (x, y0), (x0 + spine_w, y0)))
        pieces.append(('line', (x0 + spine_w, y0), (x0 + spine_w, ybot)))
        pieces.append(('line', (x0 + spine_w, ybot), (x0, ybot)))
    return pieces


def meander_outline(w, gap, L, n):
    """Serpentine of width w: n straight runs of length L joined by semicircular turns of
    centreline radius R = (w + gap) / 2; the outline is the exact +-w/2 offset (lines and
    concentric arcs) plus straight end caps, one CCW loop."""
    R = (w + gap) / 2
    segs = []                                        # centreline: ('L', p0, p1) | ('A', c, a0, a1)
    for k in range(n):
        y = 2 * R * k
        if k % 2 == 0:
            segs.append(('L', (0.0, y), (L, y)))
            if k < n - 1:
                segs.append(('A', (L, y + R), -math.pi / 2, math.pi / 2))
        else:
            segs.append(('L', (L, y), (0.0, y)))
            if k < n - 1:
                segs.append(('A', (0.0, y + R), 3 * math.pi / 2, math.pi / 2))
    def off(sg, d):                                   # offset by d to the left of travel
        if sg[0] == 'L':
            (x0, y0), (x1, y1) = sg[1], sg[2]
            ln = math.hypot(x1 - x0, y1 - y0)
            nx, ny = -(y1 - y0) / ln * d, (x1 - x0) / ln * d
            return ('line', (x0 + nx, y0 + ny), (x1 + nx, y1 + ny))
        c, a0, a1 = sg[1], sg[2], sg[3]
        r = R - d if a1 > a0 else R + d               # left of a CCW arc is towards the centre
        return arc_piece(c, r, a0, a1)
    left = [off(sg, w / 2) for sg in segs]
    right = [off(sg, -w / 2) for sg in segs]
    rev = []
    for pc in reversed(right):
        if pc[0] == 'line':
            rev.append(('line', pc[2], pc[1]))
        else:
            rev.append(('conic', pc[1], pc[2], pc[3], pc[5], pc[4]))
    def end(pc):
        return pc[2] if pc[0] == 'line' else (pc[1][0] + pc[2][0] * math.cos(pc[5]), pc[1][1] + pc[2][0] * math.sin(pc[5]))
    def start(pc):
        return pc[1] if pc[0] == 'line' else (pc[1][0] + pc[2][0] * math.cos(pc[4]), pc[1][1] + pc[2][0] * math.sin(pc[4]))
    # travel direction: right offset first (CCW outline), then cap, left reversed, cap
    pcs = right + [('line', end(right[-1]), end(left[-1]))]
    lrev = []
    for pc in reversed(left):
        lrev.append(('line', pc[2], pc[1]) if pc[0] == 'line' else ('conic', pc[1], pc[2], pc[3], pc[5], pc[4]))
    pcs += lrev + [('line', start(left[0]), start(right[0]))]
    return pcs


def cases():
    out = []

    c = Case('comb_drive', 'interdigitated comb drive, filleted fingers (LWPOLYLINE bulges)')
    c.loop('ROTOR', comb_outline(0, 0, 230, 20, 11, 20, 6, 60, up=True), 0, 'lwpoly')
    c.loop('STATOR', comb_outline(10, 140, 230, 20, 11, 20, 6, 52, up=False), 0, 'polyline')
    out.append(c)

    c = Case('serpentine_spring', 'folded spring outline from LINE + ARC entities (stitched)')
    c.loop('SPRING', meander_outline(w=3.0, gap=5.0, L=120.0, n=6), 0, 'open')
    out.append(c)

    c = Case('involute_gear', 'gear tooth flanks as cubic SPLINEs, CIRCLE bore (hole)')
    z, m = 18, 4.0
    rp = z * m / 2
    ra, rf = rp + m, rp - 1.25 * m
    rb = rp * math.cos(math.radians(20))
    pieces = []
    def inv(rb_, t):
        return (rb_ * (math.cos(t) + t * math.sin(t)), rb_ * (math.sin(t) - t * math.cos(t)))
    tmax = math.sqrt((ra / rb) ** 2 - 1)
    half = math.pi / (2 * z) + (math.tan(math.radians(20)) - math.radians(20))
    for k in range(z):
        th = 2 * math.pi * k / z
        def rot(p, a):
            return (p[0] * math.cos(a) - p[1] * math.sin(a), p[0] * math.sin(a) + p[1] * math.cos(a))
        flank = [inv(rb, tmax * i / 6) for i in range(7)]
        f1 = [rot(p, th - half) for p in flank]                        # rising flank
        f2 = [rot((p[0], -p[1]), th + half) for p in reversed(flank)]  # falling flank
        kn = [0, 0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1, 1]
        a_root0 = math.atan2(f1[0][1], f1[0][0])
        pieces.append(('line', (rf * math.cos(a_root0), rf * math.sin(a_root0)), f1[0]))
        pieces.append(('spline', 3, kn, f1, []))
        a1, a2 = math.atan2(f1[-1][1], f1[-1][0]), math.atan2(f2[0][1], f2[0][0])
        while a2 < a1:
            a2 += 2 * math.pi
        pieces.append(arc_piece((0, 0), math.hypot(*f1[-1]), a1, a2))
        pieces.append(('spline', 3, kn, f2, []))
        a3 = math.atan2(f2[-1][1], f2[-1][0])
        pieces.append(('line', f2[-1], (rf * math.cos(a3), rf * math.sin(a3))))
        a4 = 2 * math.pi * (k + 1) / z - half          # angle of the next tooth's root line
        while a4 < a3:
            a4 += 2 * math.pi
        while a4 > a3 + 2 * math.pi:
            a4 -= 2 * math.pi
        pieces.append(arc_piece((0, 0), rf, a3, a4))
    # the arcs carry exact endpoints only up to float noise; the reader matches on the dbu grid
    c.loop('GEAR', pieces, 0, 'open')
    c.circle('GEAR', (0, 0), 8.0, 1, 'circle')
    out.append(c)

    c = Case('ring_resonator', 'disk/ring resonator: CIRCLE ring with CIRCLE hole, SOLID anchors')
    c.circle('RING', (0, 0), 100.0, 0)
    c.circle('RING', (0, 0), 88.0, 1)
    for a in range(4):
        r = A_rotate(90 * a + 45)
        P = [(110, -6), (140, -6), (140, 6), (110, 6)]
        Q = [xform_piece(r, ('line', p, p))[1] for p in P]
        c.dxf.solid('ANCHOR', Q[0], Q[1], Q[3], Q[2])
        c._truth('ANCHOR', 0, poly_pieces(Q))
    out.append(c)

    c = Case('perforated_membrane', 'membrane plate as HATCH: bulged polyline + circular holes')
    side, rr = 200.0, 12.0
    plate = rounded_polygon([(0, 0), (side, 0), (side, side), (0, side)], 15.0)
    loops = [('poly', [p[1] if p[0] == 'line' else (p[1][0] + p[2][0] * math.cos(p[4]), p[1][1] + p[2][0] * math.sin(p[4])) for p in plate],
              [0.0 if p[0] == 'line' else math.tan((p[5] - p[4]) / 4) for p in plate])]
    holes = []
    for i in range(5):
        for j in range(5):
            cc = (30 + 35 * i, 30 + 35 * j)
            hp = [arc_piece(cc, rr, 0, -math.pi), arc_piece(cc, rr, -math.pi, -2 * math.pi)]   # CW edges
            loops.append(('edges', hp))
            holes.append(hp)
    c.dxf.hatch('MEMBRANE', loops)
    c._truth('MEMBRANE', 0, plate)
    for hp in holes:
        c._truth('MEMBRANE', 1, hp)
    out.append(c)

    c = Case('cantilever_elliptic_tip', 'cantilever: LINEs + half ELLIPSE tip (open entities)')
    Lc, wc = 300.0, 40.0
    pcs = [('line', (0, 0), (Lc, 0)),
           ('conic', (Lc, wc / 2), (0, -wc / 2), (35.0, 0), 0.0, math.pi),
           ('line', (Lc, wc), (0, wc)), ('line', (0, wc), (0, 0))]
    c.loop('BEAM', pcs, 0, 'open')
    out.append(c)

    c = Case('spiral_inductor', 'Archimedean spiral trace: two cubic SPLINE flanks + end caps')
    a0, b, turns, wd = 20.0, 12.0 / (2 * math.pi), 3.5, 5.0
    N = 64
    def sp(t, off):
        r = a0 + b * t + off
        return (r * math.cos(t), r * math.sin(t))
    T = turns * 2 * math.pi
    outer = [sp(T * i / N, wd / 2) for i in range(N + 1)]
    inner = [sp(T * i / N, -wd / 2) for i in range(N + 1)]
    def clamped(n, deg=3):
        m = n - deg
        return [0.0] * (deg + 1) + [k / m for k in range(1, m)] + [1.0] * (deg + 1)
    kn = clamped(N + 1)
    pcs = [('spline', 3, kn, inner, []), ('line', inner[-1], outer[-1]),
           ('spline', 3, kn, list(reversed(outer)), []), ('line', outer[0], inner[0])]
    c.loop('COIL', pcs, 0, 'open')
    out.append(c)

    c = Case('torsion_mirror', 'micromirror: full ELLIPSE plate, torsion bars on another layer')
    c.dxf.ellipse('MIRROR', (0, 0), (120.0, 0), 0.6, 0, 2 * math.pi)
    c._truth('MIRROR', 0, [('conic', (0, 0), (120.0, 0), (0, 72.0), 0, 2 * math.pi)])
    c.dxf.ellipse('MIRROR', (0, 0), (0, 30.0), 0.5, 0, 2 * math.pi)                     # rotated major axis
    c._truth('MIRROR', 1, [('conic', (0, 0), (0, 30.0), (-15.0, 0), 0, 2 * math.pi)])
    c.loop('BAR', rect_pieces(120, -4, 200, 4), 0, 'lwpoly')
    c.loop('BAR', rect_pieces(-200, -4, -120, 4), 0, 'polyline')
    out.append(c)

    c = Case('microfluidic_mixer', 'serpentine channel with filleted corners (many bulges)')
    pts = [(0, 0)]
    for k in range(8):
        y = 60 * k
        pts += [(400, y), (400, y + 40), (40, y + 40), (40, y + 60)] if k < 7 else [(400, y), (400, y + 20)]
    pts += [(0, 60 * 7 + 20)]
    c.loop('CHANNEL', rounded_polygon(pts, 8.0), 0, 'lwpoly')
    out.append(c)

    c = Case('insert_arrays', 'blocks: rotated/scaled/mirrored INSERT arrays, nested blocks')
    cell = c.dxf.block('CELL', base=(5, 5))
    rp = rounded_polygon([(0, 0), (30, 0), (30, 20), (0, 20)], 4.0)
    c.loop('0', rp, 0, 'lwpoly', target=cell)
    c.dxf.circle('0', (15, 10), 5.0, target=cell)
    pair = c.dxf.block('PAIR', base=(0, 0))
    c.dxf.insert('0', 'CELL', (0, 0), target=pair)
    c.dxf.insert('0', 'CELL', (50, 0), rot=90, target=pair)
    def place(layer, A):
        Abase = affine_mul(A, A_translate(-5, -5))
        c._truth(layer, 0, rp, Abase)
        c._truth(layer, 1, [arc_piece((15, 10), 5.0, 0, 2 * math.pi)], Abase)
    c.dxf.insert('CELLS', 'CELL', (100, 100), sx=1.5, sy=1.5, rot=17, cols=4, rows=3, cs=60, rs=45)
    R = A_rotate(17)
    for j in range(3):
        for i in range(4):
            off = (R[0] * 60 * i + R[1] * 45 * j, R[2] * 60 * i + R[3] * 45 * j)
            place('CELLS', affine_mul(affine_mul(A_translate(100 + off[0], 100 + off[1]), R), A_scale(1.5, 1.5)))
    c.dxf.insert('MIRRORED', 'CELL', (-200, 50), sx=-1, sy=1, rot=33)
    place('MIRRORED', affine_mul(affine_mul(A_translate(-200, 50), A_rotate(33)), A_scale(-1, 1)))
    c.dxf.insert('NESTED', 'PAIR', (0, -300), rot=-21)
    Ap = affine_mul(A_translate(0, -300), A_rotate(-21))
    place('NESTED', Ap)
    place('NESTED', affine_mul(Ap, affine_mul(A_translate(50, 0), A_rotate(90))))
    out.append(c)

    c = Case('extrusion_flip', 'CIRCLE / LWPOLYLINE / ARC chain in OCS with extrusion (0,0,-1)')
    c.circle('FLIP', (50, 20), 10.0, 0, extr=-1)
    P = [(100, 0), (160, 0), (160, 40), (100, 40)]
    c.dxf.lwpoly('FLIP', P, [0, 0.4, 0, 0], True, extr=-1)
    m = lambda p: (-p[0], p[1])
    pcs = []
    for i in range(4):
        a, b = P[i], P[(i + 1) % 4]
        if i == 1:
            th = 4 * math.atan(0.4)
            d = math.hypot(b[0] - a[0], b[1] - a[1]); h = (d / 2) / math.tan(th / 2)
            mm = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            cc = (mm[0] - (b[1] - a[1]) / d * h, mm[1] + (b[0] - a[0]) / d * h)
            R0 = math.hypot(a[0] - cc[0], a[1] - cc[1]); a0 = math.atan2(a[1] - cc[1], a[0] - cc[0])
            pcs.append(('conic', m(cc), (-R0, 0), (0, R0), a0, a0 + th))
        else:
            pcs.append(('line', m(a), m(b)))
    c._truth('FLIP', 0, pcs)
    out.append(c)

    c = Case('allangle_polygons', 'rotated rectangles at irrational angles, stars, n-gons to 360')
    for k, ang in enumerate([math.degrees(1), 7.5, 33.3333, 45, 60 + math.sqrt(2)]):
        r = math.radians(ang)
        cx, cy = 100 * k, 0
        P = [(cx + 30 * math.cos(r) * sx - 8 * math.sin(r) * sy, cy + 30 * math.sin(r) * sx + 8 * math.cos(r) * sy)
             for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        c.loop('RECTS', poly_pieces(P), 0, 'lwpoly')
    for k, n in enumerate([5, 7, 11]):
        P = []
        for i in range(2 * n):
            rr = 40 if i % 2 == 0 else 17
            a = math.pi * i / n + 0.1
            P.append((100 * k + rr * math.cos(a), 200 + rr * math.sin(a)))
        c.loop('STARS', poly_pieces(P), 0, 'polyline')
    for k, n in enumerate([3, 6, 13, 64, 180, 360]):
        P = [(120 * k + 50 * math.cos(2 * math.pi * i / n + 0.05), 400 + 50 * math.sin(2 * math.pi * i / n + 0.05)) for i in range(n)]
        c.loop('NGONS', poly_pieces(P), 0, 'polyline')
    out.append(c)

    c = Case('hatch_mixed_edges', 'HATCH edge path with line, arc, ellipse and spline edges')
    pcs = [('line', (0, 0), (100, 0)),
           arc_piece((100, 30), 30, -math.pi / 2, math.pi / 2),
           ('spline', 3, [0, 0, 0, 0, 1, 1, 1, 1], [(100, 60), (70, 90), (30, 40), (0, 60)], []),
           ('conic', (0, 30), (0, 30), (25.0, 0), 0.0, math.pi)]
    c.loop('HATCHED', pcs, 0, 'hatch')
    out.append(c)

    c = Case('rational_spline_circle', 'exact circle as a rational quadratic SPLINE; ELLIPSE circle')
    c.circle('RSPLINE', (0, 0), 50.0, 0, 'spline')
    c.circle('RSPLINE', (0, 0), 20.0, 1, 'ellipse')
    out.append(c)

    c = Case('wide_polyline', 'LWPOLYLINE with constant width (outlined per segment)')
    c.dxf.lwpoly('TRACE', [(0, 0), (100, 0), (100, 80)], [0, 0, 0], False, width=6.0)
    # truth: union of two 6-wide rectangles, butt ends, mitred corner (overlap at the corner)
    c._truth('TRACE', 0, poly_pieces([(0, -3), (103, -3), (103, 3), (0, 3)]))
    c._truth('TRACE', 0, poly_pieces([(97, -3), (103, -3), (103, 80), (97, 80)]))
    c.exact_area = False                     # overlapping depth-0 loops: union area != sum
    out.append(c)
    return out


if __name__ == '__main__':
    outdir = sys.argv[1] if len(sys.argv) > 1 else 'out'
    for c in cases():
        doc = c.write(outdir)
        print(c.name, {k: round(v['area'], 3) for k, v in doc['layers'].items()})
