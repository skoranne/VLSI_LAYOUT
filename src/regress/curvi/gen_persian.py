#!/usr/bin/env python3
# File   : gen_persian.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Parameterized, RATIONAL compass-and-straightedge constructions of curvilinear Persian
#          ornament (Shamseh, curved Girih, Islimi scrolls, knotwork, Seed-of-Life rosette) as
#          multi-layer stress designs for the curvilinear / any-angle Boolean engines.
#
#   gen_persian.py OUTDIR [--fold 6,8,10,12] [--rot 0] [--prime 5,13,17,29] [--name P]
#                         [--tol 1] [--islimi-arcs 7] [--bulge-petal F] ...
#
# Writes per design NAME (= persian_f<fold>_r<rot>):
#   NAME.dxf          exact geometry: CIRCLEs and closed LWPOLYLINEs of circular arcs (bulges)
#   NAME.layermap     "DXF_LAYER L D" for db_dxf2oas / MAGPARSER_DXF_LAYERMAP
#   NAME.loops.json   independent flattening (chord sagitta <= tol dbu, integer vertices) of
#                     every loop with its nesting depth; kl_persian_oas.py turns it into NAME.oas
#   NAME.truth.json   exact area per layer (rational vertices/bulges, arc segments in fsum)
#
# RATIONAL construction
#   * The "divided circle" of unity is the integer circle x^2 + y^2 = R0^2 with R0 a product of
#     primes = 1 (mod 4) (default 5*13*17*29 = 32045 dbu): it carries 4*3^k lattice points, so the
#     n-fold division picks, for each angle 2*pi*k/n + rot, the nearest *integer* point U_k that
#     lies EXACTLY on the circle (a Pythagorean triple). Concentric harmonics are j*U_k on the
#     integer circle of radius j*R0: every "compass" incidence of the construction (a grid point
#     on a ring, rings through grid points, petals meeting at the centre) is exact in Z.
#   * Every curve is a circular arc between integer grid points with a RATIONAL bulge b =
#     tan(theta/4) (a Fraction with bounded denominator): centre = mid + (1/b - b)/4 * perp(chord)
#     and radius^2 are rational, so the arcs are exactly the compass arcs of the construction.
#     Full circles have integer centres and integer radii.
#   * Islimi scrolls (shifting compass centres, shrinking radius) round their arc endpoints to the
#     integer grid; the arcs stay exact (endpoints + rational bulge), only G1 tangency is approximate.
#
# Layers (within one layer loops are disjoint or nested; overlaps happen between layers):
#   1 ROSETTE   n lens petals O..P_k (two arcs of rational bulge) meeting in an n-fold pinch at O
#   2 SHAMSEH   sunburst medallion: scalloped outer border (2n outward lobes), scalloped hole,
#               an n-pointed curved star inside the hole, a circular hole in the star (depth 0..3)
#   3 GIRIH_A   curved-Girih strapwork: 2n-point star band with undulating (alternating) arcs
#   4 GIRIH_B   the same band rotated by pi/(2n): dense arc-arc crossings with GIRIH_A
#   5 ISLIMI    n spiral scroll ribbons (tangent arcs of shrinking radius, semicircular caps),
#               chirality alternating per wedge
#   6 KNOT_E    rings (annuli of integer circles) on the even grid points
#   7 KNOT_O    rings on the odd grid points: interlocking with KNOT_E
#   8 HARMONIC  concentric harmonic rings (nested circles, depth 0..k), some radii shared with the
#               grid points of other layers (vertices exactly on arcs: tangency / incidence)
#   9 SHADOW    the SHAMSEH and ROSETTE arcs again, flattened with a different chord count: in the
#               OASIS the two polylines of the same arc cross each other at tiny angles (near-
#               degenerate crossings, huge denominators); in the DXF they are identical arcs
import argparse
import json
import math
import os
import sys
from fractions import Fraction
from bisect import bisect_left

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'dxf'))
from dxfgen import Dxf  # noqa: E402

LAYERS = [('ROSETTE', 1), ('SHAMSEH', 2), ('GIRIH_A', 3), ('GIRIH_B', 4), ('ISLIMI', 5),
          ('KNOT_E', 6), ('KNOT_O', 7), ('HARMONIC', 8), ('SHADOW', 9)]


# ----------------------------------------------------------------------------- the divided circle
class DividedCircle:
    """All integer points of x^2 + y^2 = R0^2, sorted by angle."""

    def __init__(self, R0):
        self.R0 = R0
        pts = set()
        for x in range(0, R0 + 1):
            y2 = R0 * R0 - x * x
            y = math.isqrt(y2)
            if y * y == y2:
                for sx in (1, -1):
                    for sy in (1, -1):
                        pts.add((sx * x, sy * y))
        self.pts = sorted(pts, key=lambda p: math.atan2(p[1], p[0]) % (2 * math.pi))
        self.ang = [math.atan2(p[1], p[0]) % (2 * math.pi) for p in self.pts]

    def nearest(self, theta):
        """Integer point exactly on the circle nearest to angle theta."""
        t = theta % (2 * math.pi)
        i = bisect_left(self.ang, t)
        best = None
        for j in (i - 1, i, i + 1):
            jj = j % len(self.pts)
            d = abs((self.ang[jj] - t + math.pi) % (2 * math.pi) - math.pi)
            if best is None or d < best[0]:
                best = (d, self.pts[jj])
        return best[1]

    def division(self, m, rot):
        """m-fold division starting at angle rot (radians): integer unit points U_k."""
        return [self.nearest(rot + 2 * math.pi * k / m) for k in range(m)]


def rat_bulge(theta, den=4096):
    """Rational bulge tan(theta/4) of an arc with included angle theta (signed)."""
    return Fraction(math.tan(theta / 4.0)).limit_denominator(den)


# ----------------------------------------------------------------------------- arc geometry
def arc_center(p0, p1, b):
    """Exact (Fraction) centre and radius^2 of the arc p0->p1 with bulge b (b != 0)."""
    b = Fraction(b)
    mx, my = Fraction(p0[0] + p1[0], 2), Fraction(p0[1] + p1[1], 2)
    dx, dy = Fraction(p1[0] - p0[0]), Fraction(p1[1] - p0[1])
    k = (1 / b - b) / 4
    cx, cy = mx - k * dy, my + k * dx          # centre is left of the chord for b > 0 (ccw arc)
    r2 = (p0[0] - cx) ** 2 + (p0[1] - cy) ** 2
    return (cx, cy), r2


def seg_area2(p0, p1, b):
    """2 * signed area of the region between chord p0->p1 and its arc (positive when the arc is
    a ccw arc, i.e. b > 0, so that loop area = polygon area + sum of these)."""
    if b == 0:
        return 0.0
    th = 4.0 * math.atan(float(b))
    chord2 = float((p1[0] - p0[0]) ** 2 + (p1[1] - p0[1]) ** 2)
    s = math.sin(th / 2.0)
    r2 = chord2 / (4.0 * s * s)
    # circular segment area = r^2/2 (|th| - sin|th|). A ccw arc (b > 0) from p0 to p1 lies to
    # the right of the chord: arc + return chord is a ccw curve, so the segment adds +area.
    return math.copysign(r2 * (abs(th) - math.sin(abs(th))), float(b))


def loop_area2(loop):
    """2 * signed area of a loop [(pt, bulge_to_next)]; integer polygon part exact."""
    n = len(loop)
    poly = 0
    segs = []
    for i in range(n):
        (x0, y0), b = loop[i]
        x1, y1 = loop[(i + 1) % n][0]
        poly += x0 * y1 - x1 * y0
        segs.append(seg_area2((x0, y0), (x1, y1), b))
    return math.fsum([float(poly)] + segs)


def loop_perimeter(loop):
    n = len(loop)
    L = []
    for i in range(n):
        p0, b = loop[i]
        p1 = loop[(i + 1) % n][0]
        c = math.dist(p0, p1)
        if b == 0:
            L.append(c)
        else:
            th = 4.0 * math.atan(abs(float(b)))
            L.append(c * (th / 2.0) / math.sin(th / 2.0))
    return math.fsum(L)


def flatten_loop(loop, tol):
    """Independent flattening: arc vertices ON the arc, chord sagitta <= tol, rounded to Z."""
    out = []
    n = len(loop)
    for i in range(n):
        p0, b = loop[i]
        p1 = loop[(i + 1) % n][0]
        out.append((int(p0[0]), int(p0[1])))
        if b == 0:
            continue
        (cx, cy), r2 = arc_center(p0, p1, b)
        cx, cy, r = float(cx), float(cy), math.sqrt(float(r2))
        th = 4.0 * math.atan(float(b))
        a0 = math.atan2(p0[1] - cy, p0[0] - cx)
        step = 2.0 * math.acos(max(-1.0, 1.0 - tol / r)) if r > tol else math.pi / 2
        m = max(1, int(math.ceil(abs(th) / step)))
        for k in range(1, m):
            a = a0 + th * k / m
            out.append((int(round(cx + r * math.cos(a))), int(round(cy + r * math.sin(a)))))
    # drop consecutive duplicates (rounding)
    ded = [out[0]]
    for p in out[1:]:
        if p != ded[-1]:
            ded.append(p)
    while len(ded) > 1 and ded[-1] == ded[0]:
        ded.pop()
    return ded


def circle_loop(c, r):
    """A full circle as two half arcs (bulge 1) between integer points: exact."""
    return [((c[0] + r, c[1]), Fraction(1)), ((c[0] - r, c[1]), Fraction(1))]


def seg_cross(a, b, c, d):
    def o(p, q, r):
        v = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        return (v > 0) - (v < 0)
    return o(a, b, c) * o(a, b, d) < 0 and o(c, d, a) * o(c, d, b) < 0


def polys_cross(P, Q, same=False, cell=None):
    """True if the flattened loops properly cross (uniform-grid bucketing of Q's edges)."""
    nq = len(Q)
    if cell is None:
        xs = [p[0] for p in Q]; ys = [p[1] for p in Q]
        cell = max(64, int(4 * max(max(xs) - min(xs), max(ys) - min(ys)) / max(nq, 1)))
    grid = {}
    for j in range(nq):
        c, d = Q[j], Q[(j + 1) % nq]
        for gx in range(min(c[0], d[0]) // cell, max(c[0], d[0]) // cell + 1):
            for gy in range(min(c[1], d[1]) // cell, max(c[1], d[1]) // cell + 1):
                grid.setdefault((gx, gy), []).append(j)
    npn = len(P)
    for i in range(npn):
        a, b = P[i], P[(i + 1) % npn]
        seen = set()
        for gx in range(min(a[0], b[0]) // cell, max(a[0], b[0]) // cell + 1):
            for gy in range(min(a[1], b[1]) // cell, max(a[1], b[1]) // cell + 1):
                for j in grid.get((gx, gy), ()):
                    if j in seen:
                        continue
                    seen.add(j)
                    if same and (abs(i - j) <= 1 or {i, j} == {0, npn - 1}):
                        continue
                    if seg_cross(a, b, Q[j], Q[(j + 1) % nq]):
                        return True
    return False


def bbox_disjoint(P, Q):
    return (max(p[0] for p in P) < min(q[0] for q in Q) or max(q[0] for q in Q) < min(p[0] for p in P) or
            max(p[1] for p in P) < min(q[1] for q in Q) or max(q[1] for q in Q) < min(p[1] for p in P))


# ----------------------------------------------------------------------------- the construction
class Persian:
    def __init__(self, a):
        self.a = a
        R0 = 1
        for p in a.prime:
            R0 *= p
        self.R0 = R0
        self.C = DividedCircle(R0)
        self.n = a.fold
        self.rot = math.radians(a.rot)
        self.layers = {name: [] for name, _ in LAYERS}     # name -> [(depth, loop, kind, extra)]

    def P(self, j, U):
        return (j * U[0], j * U[1])

    def add(self, layer, depth, loop, circle=None):
        self.layers[layer].append((depth, loop, circle))

    # 1 -- Seed of Life rosette: lens petals O..P_k bounded by arcs of rational bulge
    def rosette(self):
        n, U = self.n, self.C.division(self.n, self.rot)
        half = 0.80 * math.pi / n                         # petal half-angle at the tips < pi/n
        b = rat_bulge(2.0 * half)
        O = (0, 0)
        for k in range(n):
            Pk = self.P(6, U[k])
            self.add('ROSETTE', 0, [(O, b), (Pk, b)])

    # 2 -- Shamseh: scalloped medallion with nested curved star and a circular eye
    def shamseh(self):
        n = self.n
        U2 = self.C.division(2 * n, self.rot)
        Un = self.C.division(n, self.rot + math.pi / n)
        lobe = rat_bulge(math.radians(self.a.lobe_deg))   # outward lobes
        outer = [(self.P(20, U2[k]), lobe) for k in range(2 * n)]
        inner = [(self.P(16, U2[k]), lobe * Fraction(1, 2)) for k in range(2 * n)]
        self.add('SHAMSEH', 0, outer)
        self.add('SHAMSEH', 1, inner)
        # curved star: n points at radius 13 alternating with radius 6 (on the n-division
        # shifted by pi/n), concave sides
        Ui = self.C.division(n, self.rot)
        star = []
        sb = rat_bulge(math.radians(24.0))
        for k in range(n):
            star.append((self.P(13, Ui[k]), sb))
            star.append((self.P(6, Un[k]), sb))
        self.add('SHAMSEH', 2, star)
        self.add('SHAMSEH', 3, circle_loop((0, 0), 3 * self.R0), circle=((0, 0), 3 * self.R0))

    # 3/4 -- curved Girih strapwork bands: undulating 2n-point stars
    def girih(self, layer, phase):
        n = self.n
        U = self.C.division(4 * n, self.rot + phase)
        ub = rat_bulge(math.radians(self.a.girih_deg))
        outer, inner = [], []
        for k in range(2 * n):
            ro, ri = (15, 12) if k % 2 == 0 else (11, 8)
            sgn = 1 if k % 2 == 0 else -1
            outer.append((self.P(ro, U[2 * k]), sgn * ub))
            inner.append((self.P(ri, U[2 * k]), sgn * ub))
        self.add(layer, 0, outer)
        self.add(layer, 1, inner)

    # 5 -- Islimi: spiral scroll ribbons, tangent arcs of shrinking radius
    def islimi(self):
        n, R0, a = self.n, self.R0, self.a
        U = self.C.division(n, self.rot + math.pi / n)
        w = a.ribbon * R0
        wedge = 2.0 * math.pi * 17.0 * R0 / n
        r0 = min(0.16 * wedge, 2.2 * R0)
        th = math.radians(a.islimi_turn)
        b = rat_bulge(th)
        th = 4.0 * math.atan(float(b))                    # the exact angle of the rational bulge
        for k in range(n):
            chir = 1 if k % 2 == 0 else -1
            S = self.P(17, U[k])
            ang = math.atan2(S[1], S[0]) + math.pi / 2 * chir      # tangential start heading
            pts = [(float(S[0]), float(S[1]))]
            heads = [ang]
            r = r0
            for _ in range(a.islimi_arcs):
                if r < 1.6 * w:
                    break
                ch = 2.0 * r * math.sin(th / 2.0)
                mid = ang + chir * th / 2.0
                p = (pts[-1][0] + ch * math.cos(mid), pts[-1][1] + ch * math.sin(mid))
                ang += chir * th
                pts.append(p); heads.append(ang)
                r *= a.islimi_shrink
            if len(pts) < 3:
                continue
            m = len(pts) - 1
            # offsets: left normal of the heading
            L = [(round(p[0] - w / 2 * math.sin(h)), round(p[1] + w / 2 * math.cos(h))) for p, h in zip(pts, heads)]
            Rr = [(round(p[0] + w / 2 * math.sin(h)), round(p[1] - w / 2 * math.cos(h))) for p, h in zip(pts, heads)]
            bb = b * chir
            loop = []
            for i in range(m):
                loop.append((L[i], bb))
            loop.append((L[m], Fraction(-1)))         # end cap: left -> front -> right is cw
            for i in range(m, 0, -1):
                loop.append((Rr[i], -bb))
            loop.append((Rr[0], Fraction(-1)))        # start cap: right -> back -> left is cw
            self.add('ISLIMI', 0, loop)

    # 6/7 -- knotwork rings on even / odd grid points
    def knots(self):
        R0 = self.R0
        m = self.n if self.n % 2 == 0 else 2 * self.n    # even count: alternation closes
        U = self.C.division(m, self.rot)
        jr = 23
        d1 = 2 * jr * R0 * math.sin(math.pi / m)          # neighbour distance (other layer)
        d2 = 2 * jr * R0 * math.sin(2 * math.pi / m)      # same-layer neighbour distance
        rc = int((d1 + 0.55 * (d2 - d1)) / 2)             # d1 < 2 rc < d2: interlock across layers
        wr = max(int(self.a.ribbon * R0), 1)
        for k in range(m):
            c = self.P(jr, U[k])
            lay = 'KNOT_E' if k % 2 == 0 else 'KNOT_O'
            self.add(lay, 0, circle_loop(c, rc), circle=(c, rc))
            self.add(lay, 1, circle_loop(c, rc - wr), circle=(c, rc - wr))

    # 8 -- concentric harmonics: nested integer circles (some radii shared with grid points)
    def harmonics(self):
        R0 = self.R0
        radii = [26, 24, 20, 17, 13, 9, 6, 3]           # 20, 13, 6, 3: grid-point radii of others
        for d, j in enumerate(radii):
            self.add('HARMONIC', d, circle_loop((0, 0), j * R0), circle=((0, 0), j * R0))

    def shadow(self):
        for lay in ('SHAMSEH', 'ROSETTE'):
            for d, loop, circ in self.layers[lay]:
                if lay == 'ROSETTE' or d >= 2:
                    continue                                  # disjoint from the SHAMSEH band
                self.layers['SHADOW'].append((d, loop, circ))

    def build(self):
        self.rosette()
        self.shamseh()
        self.girih('GIRIH_A', 0.0)
        self.girih('GIRIH_B', math.pi / (2 * self.n))
        self.islimi()
        self.knots()
        self.harmonics()
        self.shadow()

    # ------------------------------------------------------------------------- validation
    def validate(self, flat):
        """Loops of one layer must not cross (disjoint or nested), no loop may self-cross."""
        bad = []
        for name, _ in LAYERS:
            F = flat[name]
            for i, P in enumerate(F):
                if len(P) < 3 or polys_cross(P, P, same=True):
                    bad.append('%s loop %d self-crosses' % (name, i))
            for i in range(len(F)):
                for j in range(i + 1, len(F)):
                    if not bbox_disjoint(F[i], F[j]) and polys_cross(F[i], F[j]):
                        bad.append('%s loops %d,%d cross' % (name, i, j))
        return bad

    # ------------------------------------------------------------------------- output
    def write(self, outdir, name):
        a = self.a
        um = 1000.0                                       # dbu = 1 nm, drawing unit = um
        D = Dxf()
        flat, depth, truth = {}, {}, {}
        for lname, lnum in LAYERS:
            flat[lname], depth[lname] = [], []
            A2 = []
            per = []
            for d, loop, circ in self.layers[lname]:
                if circ is not None:
                    c, r = circ
                    D.circle(lname, (c[0] / um, c[1] / um), r / um)
                    A2.append((-1) ** d * 2.0 * math.pi * float(r) * float(r))
                    per.append(2.0 * math.pi * r)
                else:
                    pts = [(p[0] / um, p[1] / um) for p, _ in loop]
                    D.lwpoly(lname, pts, [float(b) for _, b in loop], True)
                    A2.append((-1) ** d * abs(loop_area2(loop)))
                    per.append(loop_perimeter(loop))
                flat[lname].append(flatten_loop(loop, a.tol * (0.37 if lname == 'SHADOW' else 1.0)))
                depth[lname].append(d)
            truth[lname] = {'layer': lnum, 'area': math.fsum(A2) / 2.0, 'perimeter': math.fsum(per),
                            'loops': len(self.layers[lname])}
        bad = self.validate(flat)
        if bad:
            for s in bad[:20]:
                print('PERSIAN INVALID ' + name + ': ' + s)
            return False
        base = os.path.join(outdir, name)
        D.write(base + '.dxf', insunits=13)
        with open(base + '.layermap', 'w') as f:
            for lname, lnum in LAYERS:
                f.write('%s %d 0\n' % (lname, lnum))
        json.dump({'layers': {lname: {'layer': lnum, 'loops': flat[lname], 'depth': depth[lname]}
                              for lname, lnum in LAYERS}}, open(base + '.loops.json', 'w'))
        json.dump({'name': name, 'fold': self.n, 'rot_deg': a.rot, 'R0': self.R0, 'dbu_um': 0.001,
                   'tol_dbu': a.tol, 'lattice_points': len(self.C.pts), 'layers': truth},
                  open(base + '.truth.json', 'w'), indent=1)
        nv = sum(len(P) for L in flat.values() for P in L)
        print('PERSIAN %s fold=%d rot=%g R0=%d lattice=%d loops=%d flat_vertices=%d' %
              (name, self.n, a.rot, self.R0, len(self.C.pts), sum(len(v) for v in self.layers.values()), nv))
        return True


def main():
    ap = argparse.ArgumentParser(description='Rational curvilinear Persian ornament designs (DXF + flattened loops)')
    ap.add_argument('outdir')
    ap.add_argument('--fold', default='6,8,10,12', help='comma list of symmetry orders n')
    ap.add_argument('--rot', default='0', help='comma list of global rotations (deg)')
    ap.add_argument('--prime', default='5,13,17,29', help='primes = 1 mod 4: R0 = product')
    ap.add_argument('--tol', type=float, default=1.0, help='flattening sagitta (dbu)')
    ap.add_argument('--lobe-deg', dest='lobe_deg', type=float, default=150.0)
    ap.add_argument('--girih-deg', dest='girih_deg', type=float, default=40.0)
    ap.add_argument('--ribbon', type=float, default=0.30, help='ribbon width / R0')
    ap.add_argument('--islimi-arcs', dest='islimi_arcs', type=int, default=9)
    ap.add_argument('--islimi-turn', dest='islimi_turn', type=float, default=80.0)
    ap.add_argument('--islimi-shrink', dest='islimi_shrink', type=float, default=0.80)
    a0 = ap.parse_args()
    for p in (int(x) for x in a0.prime.split(',')):
        if p % 4 != 1:
            sys.exit('gen_persian: prime %d is not 1 mod 4' % p)
    os.makedirs(a0.outdir, exist_ok=True)
    ok = True
    for f in (int(x) for x in a0.fold.split(',')):
        for r in (float(x) for x in a0.rot.split(',')):
            a = argparse.Namespace(**vars(a0))
            a.fold, a.rot, a.prime = f, r, [int(x) for x in a0.prime.split(',')]
            P = Persian(a)
            P.build()
            ok &= P.write(a0.outdir, 'persian_f%d_r%s' % (f, ('%g' % r).replace('.', 'p')))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
