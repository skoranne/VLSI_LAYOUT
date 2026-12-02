#!/usr/bin/env python3
# File   : dxfgen.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Minimal DXF writer plus exact "truth" geometry for the DXF and curvilinear-kernel
#          test generators (gen_mems_dxf.py, ../curvi/gen_curvi_stress.py). No ezdxf.
#
# A case is built with Case(): every add_* call writes DXF entities AND records the exact
# boundary pieces of the loops it creates (world coordinates, drawing units = micrometres):
#   ('line', p0, p1) | ('conic', c, u, v, t0, t1) | ('spline', deg, knots, cps, weights)
# with the loop's nesting depth (0 filled, 1 hole, ...). Case.write() writes NAME.dxf and
# NAME.truth.json; the truth area uses Gauss-Legendre quadrature of x dy - y dx over the exact
# pieces (relative error ~1e-15), i.e. it is exact for test purposes.
import json
import math

import numpy as np

GL_X, GL_W = np.polynomial.legendre.leggauss(32)


# ---------------------------------------------------------------------------- geometry
def affine_apply(A, p):
    a, b, c, d, tx, ty = A
    return (a * p[0] + b * p[1] + tx, c * p[0] + d * p[1] + ty)


def affine_lin(A, p):
    a, b, c, d, _, _ = A
    return (a * p[0] + b * p[1], c * p[0] + d * p[1])


def affine_mul(A, B):
    a, b, c, d, tx, ty = A
    e, f, g, h, ux, uy = B
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h,
            a * ux + b * uy + tx, c * ux + d * uy + ty)


IDENT = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)


def A_translate(x, y):
    return (1.0, 0.0, 0.0, 1.0, x, y)


def A_rotate(deg):
    r = math.radians(deg)
    return (math.cos(r), -math.sin(r), math.sin(r), math.cos(r), 0.0, 0.0)


def A_scale(sx, sy):
    return (sx, 0.0, 0.0, sy, 0.0, 0.0)


def xform_piece(A, pc):
    k = pc[0]
    if k == 'line':
        return ('line', affine_apply(A, pc[1]), affine_apply(A, pc[2]))
    if k == 'conic':
        return ('conic', affine_apply(A, pc[1]), affine_lin(A, pc[2]), affine_lin(A, pc[3]), pc[4], pc[5])
    return ('spline', pc[1], pc[2], [affine_apply(A, p) for p in pc[3]], pc[4])


def nurbs_eval(deg, knots, cps, w, t):
    n = len(cps)
    t = min(max(t, knots[deg]), knots[n])
    k = deg
    while k < n - 1 and not (t < knots[k + 1]):
        k += 1
    X = []
    for j in range(deg + 1):
        i = k - deg + j
        wi = w[i] if w else 1.0
        X.append([cps[i][0] * wi, cps[i][1] * wi, wi])
    for r in range(1, deg + 1):
        for j in range(deg, r - 1, -1):
            i = k - deg + j
            den = knots[i + deg - r + 1] - knots[i]
            a = (t - knots[i]) / den if den > 0 else 0.0
            X[j] = [(1 - a) * X[j - 1][m] + a * X[j][m] for m in range(3)]
    return (X[deg][0] / X[deg][2], X[deg][1] / X[deg][2])


def piece_points(pc, n):
    """n+1 points along a piece (for drawing and distance checks)."""
    k = pc[0]
    if k == 'line':
        return [(pc[1][0] + (pc[2][0] - pc[1][0]) * i / n, pc[1][1] + (pc[2][1] - pc[1][1]) * i / n) for i in range(n + 1)]
    if k == 'conic':
        c, u, v, t0, t1 = pc[1:]
        out = []
        for i in range(n + 1):
            t = t0 + (t1 - t0) * i / n
            out.append((c[0] + u[0] * math.cos(t) + v[0] * math.sin(t), c[1] + u[1] * math.cos(t) + v[1] * math.sin(t)))
        return out
    deg, knots, cps, w = pc[1:]
    a, b = knots[deg], knots[len(cps)]
    return [nurbs_eval(deg, knots, cps, w, a + (b - a) * i / n) for i in range(n + 1)]


def piece_area2(pc):
    """Integral of x dy - y dx along the piece (twice the signed area contribution)."""
    k = pc[0]
    if k == 'line':
        (x0, y0), (x1, y1) = pc[1], pc[2]
        return x0 * y1 - x1 * y0
    if k == 'conic':
        c, u, v, t0, t1 = pc[1:]
        nseg = max(1, int(math.ceil(abs(t1 - t0) / (math.pi / 6))))
        tot = 0.0
        for s in range(nseg):
            a = t0 + (t1 - t0) * s / nseg
            b = t0 + (t1 - t0) * (s + 1) / nseg
            ts = (b - a) / 2 * GL_X + (a + b) / 2
            x = c[0] + u[0] * np.cos(ts) + v[0] * np.sin(ts)
            y = c[1] + u[1] * np.cos(ts) + v[1] * np.sin(ts)
            dx = -u[0] * np.sin(ts) + v[0] * np.cos(ts)
            dy = -u[1] * np.sin(ts) + v[1] * np.cos(ts)
            tot += float(np.sum(GL_W * (x * dy - y * dx))) * (b - a) / 2
        return tot
    deg, knots, cps, w = pc[1:]
    tot = 0.0
    brk = sorted(set(knots[deg:len(cps) + 1]))
    for a, b in zip(brk, brk[1:]):
        for s in range(4):
            aa, bb = a + (b - a) * s / 4, a + (b - a) * (s + 1) / 4
            h = (bb - aa) * 1e-6
            for xg, wg in zip(GL_X, GL_W):
                t = (bb - aa) / 2 * xg + (aa + bb) / 2
                p = nurbs_eval(deg, knots, cps, w, t)
                pm = nurbs_eval(deg, knots, cps, w, max(aa, t - h))
                pp = nurbs_eval(deg, knots, cps, w, min(bb, t + h))
                dt = min(bb, t + h) - max(aa, t - h)
                dx, dy = (pp[0] - pm[0]) / dt, (pp[1] - pm[1]) / dt
                tot += wg * (p[0] * dy - p[1] * dx) * (bb - aa) / 2
    return tot


def loop_area(pieces):
    return 0.5 * sum(piece_area2(p) for p in pieces)


def arc_piece(c, r, a0, a1):
    """Circular arc from angle a0 to a1 (radians; a1 < a0 = clockwise)."""
    return ('conic', c, (r, 0.0), (0.0, r), a0, a1)


def bulge_of(pc):
    """DXF bulge of a circular conic piece (tan of a quarter of the signed included angle)."""
    return math.tan((pc[5] - pc[4]) / 4)


def piece_start(pc):
    return piece_points(pc, 1)[0]


def piece_end(pc):
    return piece_points(pc, 1)[-1]


def rounded_polygon(pts, r):
    """Closed polygon (CCW) with every corner filleted by radius r: list of line/arc pieces."""
    n = len(pts)
    pieces = []
    tangents = []
    for i in range(n):
        p0, p1, p2 = pts[i - 1], pts[i], pts[(i + 1) % n]
        d1 = (p1[0] - p0[0], p1[1] - p0[1]); l1 = math.hypot(*d1); d1 = (d1[0] / l1, d1[1] / l1)
        d2 = (p2[0] - p1[0], p2[1] - p1[1]); l2 = math.hypot(*d2); d2 = (d2[0] / l2, d2[1] / l2)
        turn = math.atan2(d1[0] * d2[1] - d1[1] * d2[0], d1[0] * d2[0] + d1[1] * d2[1])
        t = r * math.tan(abs(turn) / 2)
        a = (p1[0] - d1[0] * t, p1[1] - d1[1] * t)
        b = (p1[0] + d2[0] * t, p1[1] + d2[1] * t)
        sgn = 1 if turn > 0 else -1
        c = (a[0] - d1[1] * r * sgn, a[1] + d1[0] * r * sgn)
        a0 = math.atan2(a[1] - c[1], a[0] - c[0])
        tangents.append((a, b, arc_piece(c, r, a0, a0 + turn)))
    for i in range(n):
        a, b, arc = tangents[i]
        pieces.append(arc)
        na = tangents[(i + 1) % n][0]
        pieces.append(('line', b, na))
    return pieces


# ---------------------------------------------------------------------------- DXF writer
class Dxf:
    def __init__(self):
        self.ents = []                  # lists of (code, value)
        self.blocks = {}                # name -> (base, [ents])
        self.layers = set()

    @staticmethod
    def _f(v):
        return repr(float(v))

    def _e(self, typ, layer, pairs, target=None):
        self.layers.add(layer)
        rec = [(0, typ), (8, layer)] + pairs
        (self.ents if target is None else target).append(rec)

    def line(self, layer, p0, p1, target=None):
        self._e('LINE', layer, [(10, p0[0]), (20, p0[1]), (30, 0), (11, p1[0]), (21, p1[1]), (31, 0)], target)

    def circle(self, layer, c, r, extr=1, target=None):
        ex = [] if extr == 1 else [(210, 0), (220, 0), (230, -1)]
        self._e('CIRCLE', layer, [(10, c[0]), (20, c[1]), (30, 0), (40, r)] + ex, target)

    def arc(self, layer, c, r, a0deg, a1deg, extr=1, target=None):
        ex = [] if extr == 1 else [(210, 0), (220, 0), (230, -1)]
        self._e('ARC', layer, [(10, c[0]), (20, c[1]), (30, 0), (40, r), (50, a0deg), (51, a1deg)] + ex, target)

    def ellipse(self, layer, c, major, ratio, t0, t1, target=None):
        self._e('ELLIPSE', layer, [(10, c[0]), (20, c[1]), (30, 0), (11, major[0]), (21, major[1]), (31, 0),
                                   (40, ratio), (41, t0), (42, t1)], target)

    def lwpoly(self, layer, pts, bulges, closed, width=0.0, extr=1, target=None):
        pr = [(90, len(pts)), (70, 1 if closed else 0)]
        if width > 0:
            pr.append((43, width))
        for p, b in zip(pts, bulges):
            pr += [(10, p[0]), (20, p[1])]
            if b != 0:
                pr.append((42, b))
        if extr != 1:
            pr += [(210, 0), (220, 0), (230, -1)]
        self._e('LWPOLYLINE', layer, pr, target)

    def polyline(self, layer, pts, bulges, closed, target=None):
        recs = [(66, 1), (10, 0), (20, 0), (30, 0), (70, 1 if closed else 0)]
        self._e('POLYLINE', layer, recs, target)
        tgt = self.ents if target is None else target
        for p, b in zip(pts, bulges):
            v = [(0, 'VERTEX'), (8, layer), (10, p[0]), (20, p[1]), (30, 0)]
            if b != 0:
                v.append((42, b))
            tgt.append(v)
        tgt.append([(0, 'SEQEND'), (8, layer)])

    def spline(self, layer, deg, knots, cps, w, closed=False, target=None):
        rational = bool(w) and any(abs(x - 1) > 1e-15 for x in w)
        flags = 8 | (4 if rational else 0) | (1 if closed else 0)
        pr = [(70, flags), (71, deg), (72, len(knots)), (73, len(cps)), (74, 0)]
        pr += [(40, k) for k in knots]
        if rational:
            pr += [(41, x) for x in w]
        for p in cps:
            pr += [(10, p[0]), (20, p[1]), (30, 0)]
        self._e('SPLINE', layer, pr, target)

    def solid(self, layer, p1, p2, p3, p4, target=None):
        self._e('SOLID', layer, [(10, p1[0]), (20, p1[1]), (30, 0), (11, p2[0]), (21, p2[1]), (31, 0),
                                 (12, p3[0]), (22, p3[1]), (32, 0), (13, p4[0]), (23, p4[1]), (33, 0)], target)

    def hatch(self, layer, loops, target=None):
        """loops: [('poly', pts, bulges)] or [('edges', [pieces])] (circular conic pieces as arc
        edges with ccw=1 when counter-clockwise, ellipse conics as ellipse edges, splines)."""
        pr = [(10, 0), (20, 0), (30, 0), (210, 0), (220, 0), (230, 1), (2, 'SOLID'), (70, 1), (71, 0), (91, len(loops))]
        for lp in loops:
            if lp[0] == 'poly':
                pts, bl = lp[1], lp[2]
                hasb = any(b != 0 for b in bl)
                pr += [(92, 2), (72, 1 if hasb else 0), (73, 1), (93, len(pts))]
                for p, b in zip(pts, bl):
                    pr += [(10, p[0]), (20, p[1])]
                    if hasb:
                        pr.append((42, b))
                pr += [(97, 0)]
            else:
                pcs = lp[1]
                pr += [(92, 1), (93, len(pcs))]
                for pc in pcs:
                    if pc[0] == 'line':
                        pr += [(72, 1), (10, pc[1][0]), (20, pc[1][1]), (11, pc[2][0]), (21, pc[2][1])]
                    elif pc[0] == 'conic':
                        c, u, v, t0, t1 = pc[1:]
                        if u[0] * v[1] - u[1] * v[0] < 0:       # DXF wants v = ratio * perp(u)
                            v, t0, t1 = (-v[0], -v[1]), -t0, -t1
                        ru, rv = math.hypot(*u), math.hypot(*v)
                        ccw = 1 if t1 > t0 else 0
                        a0, a1 = math.degrees(t0), math.degrees(t1)
                        if not ccw:
                            a0, a1 = -a0, -a1
                        if abs(ru - rv) < 1e-12 * max(ru, 1) and abs(u[0] * v[0] + u[1] * v[1]) < 1e-9 * ru * ru:
                            pr += [(72, 2), (10, c[0]), (20, c[1]), (40, ru), (50, a0), (51, a1), (73, ccw)]
                        else:
                            pr += [(72, 3), (10, c[0]), (20, c[1]), (11, u[0]), (21, u[1]), (40, rv / ru),
                                   (50, a0), (51, a1), (73, ccw)]
                    else:
                        deg, knots, cps, w = pc[1:]
                        rat = 1 if w else 0
                        pr += [(72, 4), (94, deg), (73, rat), (74, 0), (95, len(knots)), (96, len(cps))]
                        pr += [(40, k) for k in knots]
                        for i, p in enumerate(cps):
                            pr += [(10, p[0]), (20, p[1])]
                            if rat:
                                pr.append((42, w[i]))
                        pr += [(97, 0)]
                pr += [(97, 0)]
        pr += [(75, 0), (76, 1), (98, 0)]
        self._e('HATCH', layer, pr, target)

    def insert(self, layer, name, ins, sx=1, sy=1, rot=0, cols=1, rows=1, cs=0, rs=0, target=None):
        pr = [(2, name), (10, ins[0]), (20, ins[1]), (30, 0), (41, sx), (42, sy), (50, rot)]
        if cols > 1 or rows > 1:
            pr += [(70, cols), (71, rows), (44, cs), (45, rs)]
        self._e('INSERT', layer, pr, target)

    def block(self, name, base=(0, 0)):
        ents = []
        self.blocks[name] = (base, ents)
        return ents

    def write(self, path, insunits=13):
        L = []
        def put(c, v):
            L.append(str(c))
            L.append(self._f(v) if isinstance(v, float) else str(v))
        for c, v in [(0, 'SECTION'), (2, 'HEADER'), (9, '$ACADVER'), (1, 'AC1015'), (9, '$INSUNITS'), (70, insunits),
                     (0, 'ENDSEC'), (0, 'SECTION'), (2, 'TABLES'), (0, 'TABLE'), (2, 'LAYER'), (70, len(self.layers))]:
            put(c, v)
        for ly in sorted(self.layers):
            for c, v in [(0, 'LAYER'), (2, ly), (70, 0), (62, 7), (6, 'CONTINUOUS')]:
                put(c, v)
        for c, v in [(0, 'ENDTAB'), (0, 'ENDSEC'), (0, 'SECTION'), (2, 'BLOCKS')]:
            put(c, v)
        for name, (base, ents) in self.blocks.items():
            for c, v in [(0, 'BLOCK'), (8, '0'), (2, name), (70, 0), (10, float(base[0])), (20, float(base[1])), (30, 0.0), (3, name)]:
                put(c, v)
            for rec in ents:
                for c, v in rec:
                    put(c, v)
            for c, v in [(0, 'ENDBLK'), (8, '0')]:
                put(c, v)
        for c, v in [(0, 'ENDSEC'), (0, 'SECTION'), (2, 'ENTITIES')]:
            put(c, v)
        for rec in self.ents:
            for c, v in rec:
                put(c, v)
        for c, v in [(0, 'ENDSEC'), (0, 'EOF')]:
            put(c, v)
        with open(path, 'w') as f:
            f.write('\n'.join(L) + '\n')


# ---------------------------------------------------------------------------- cases
class Case:
    """A DXF test case plus its exact truth loops."""

    def __init__(self, name, desc=''):
        self.name, self.desc = name, desc
        self.dxf = Dxf()
        self.truth = []                 # dicts: layer, depth, pieces
        self.exact_area = True          # False for self-intersecting loops (no simple truth area)

    def _truth(self, layer, depth, pieces, A=IDENT):
        self.truth.append(dict(layer=layer, depth=depth, pieces=[xform_piece(A, p) for p in pieces]))

    # loop emitters: `pieces` is a closed chain of line / circular-conic / ellipse / spline pieces
    def loop(self, layer, pieces, depth, style='lwpoly', target=None, A=IDENT):
        d = self.dxf
        if style == 'lwpoly' or style == 'polyline':
            pts, bl = [], []
            for pc in pieces:
                pts.append(piece_start(pc))
                bl.append(bulge_of(pc) if pc[0] == 'conic' else 0.0)
            (d.lwpoly if style == 'lwpoly' else d.polyline)(layer, pts, bl, True, target=target)
        elif style == 'open':
            for pc in pieces:
                if pc[0] == 'line':
                    d.line(layer, pc[1], pc[2], target=target)
                elif pc[0] == 'conic' and abs(math.hypot(*pc[2]) - math.hypot(*pc[3])) < 1e-12 and pc[2][1] == 0 and pc[3][0] == 0:
                    a0, a1 = pc[4], pc[5]
                    if a1 < a0:
                        a0, a1 = a1, a0
                    d.arc(layer, pc[1], math.hypot(*pc[2]), math.degrees(a0), math.degrees(a1), target=target)
                elif pc[0] == 'conic':
                    u, v = pc[2], pc[3]
                    ratio = math.hypot(*v) / math.hypot(*u)
                    t0, t1 = pc[4], pc[5]
                    if u[0] * v[1] - u[1] * v[0] < 0:           # DXF wants v = ratio * perp(u)
                        t0, t1 = -t0, -t1
                    if t1 < t0:
                        t0, t1 = t1, t0
                    d.ellipse(layer, pc[1], u, ratio, t0, t1, target=target)
                else:
                    d.spline(layer, pc[1], pc[2], pc[3], pc[4], target=target)
        elif style == 'hatch':
            d.hatch(layer, [('edges', pieces)], target=target)
        else:
            raise ValueError(style)
        if target is None:
            self._truth(layer, depth, pieces, A)

    def circle(self, layer, c, r, depth, style='circle', extr=1):
        if style == 'circle':
            self.dxf.circle(layer, c, r, extr=extr)
            cc = (-c[0], c[1]) if extr != 1 else c
            self._truth(layer, depth, [arc_piece(cc, r, 0, 2 * math.pi)])
        elif style == 'ellipse':
            self.dxf.ellipse(layer, c, (r, 0), 1.0, 0, 2 * math.pi)
            self._truth(layer, depth, [arc_piece(c, r, 0, 2 * math.pi)])
        elif style == 'spline':                 # exact rational quadratic circle, 9 control points
            s = math.sqrt(0.5)
            cps = [(c[0] + r, c[1]), (c[0] + r, c[1] + r), (c[0], c[1] + r), (c[0] - r, c[1] + r), (c[0] - r, c[1]),
                   (c[0] - r, c[1] - r), (c[0], c[1] - r), (c[0] + r, c[1] - r), (c[0] + r, c[1])]
            w = [1, s, 1, s, 1, s, 1, s, 1]
            kn = [0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1]
            self.dxf.spline(layer, 2, kn, cps, w, closed=False)
            self._truth(layer, depth, [arc_piece(c, r, 0, 2 * math.pi)])

    def write(self, outdir):
        import os
        os.makedirs(outdir, exist_ok=True)
        self.dxf.write(os.path.join(outdir, self.name + '.dxf'))
        layers = {}
        for t in self.truth:
            L = layers.setdefault(t['layer'], dict(loops=0, depths={}, area=0.0))
            L['loops'] += 1
            L['depths'][str(t['depth'])] = L['depths'].get(str(t['depth']), 0) + 1
            a = abs(loop_area(t['pieces']))
            L['area'] += a if t['depth'] % 2 == 0 else -a
        doc = dict(name=self.name, desc=self.desc, units_um=1.0, exact_area=self.exact_area, layers=layers,
                   loops=[dict(layer=t['layer'], depth=t['depth'],
                               pieces=[list(p) for p in t['pieces']]) for t in self.truth])
        with open(os.path.join(outdir, self.name + '.truth.json'), 'w') as f:
            json.dump(doc, f)
        return doc
