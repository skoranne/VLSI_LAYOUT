#!/usr/bin/env python3
# File   : sr_cases.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Adversarial snap-rounding inputs (two operands A and B of polygons with integer
#          vertices) taken from the configurations discussed by Hershberger (DCG 2008 and the
#          SoCG 2025 "cautionary tale"), pixel-boundary degeneracies, extreme coordinates and
#          random fuzz. Each case is (name, [(layer, [(x, y), ...]), ...]).
import math
import random

K_SAFE = 2**30 - 1


def rect(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def thin_bar(cx, cy, ang, length, width):
    """A thin quadrilateral of the given length and width through (cx, cy), rounded."""
    ux, uy = math.cos(ang), math.sin(ang)
    vx, vy = -uy, ux
    pts = []
    for su, sv in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        pts.append((round(cx + su * ux * length / 2 + sv * vx * width / 2),
                    round(cy + su * uy * length / 2 + sv * vy * width / 2)))
    return pts


def valid(poly):
    """At least 3 distinct vertices and non-zero area."""
    if len(set(poly)) < 3:
        return False
    a = 0
    for i in range(len(poly)):
        x1, y1 = poly[i]; x2, y2 = poly[(i + 1) % len(poly)]
        a += x1 * y2 - x2 * y1
    return a != 0


def deterministic():
    cases = []
    # Cautionary tale Fig. 6: the diamond edge x+y=4 passes through the lower-left corner of
    # the pixel of square vertex (2,3) (contact: it must bend); x-y=4, y-x=4, x+y=12 pass
    # through the other three corners of the other vertex pixels (no contact).
    dia = [(4, 0), (8, 4), (4, 8), (0, 4)]
    sq = rect(2, 3, 6, 5)
    cases.append(('caution_fig6_diamond', [('A', dia), ('B', sq)]))
    rot = lambda P: [(-y, x) for (x, y) in P]
    cases.append(('caution_fig6_diamond_rot90', [('A', rot(dia)), ('B', rot(sq))]))
    cases.append(('caution_fig6_diamond_rot180', [('A', rot(rot(dia))), ('B', rot(rot(sq)))]))
    # Cautionary tale Fig. 9: an L-shaped polygon ANDed with a slanted quadrilateral whose
    # long edge grazes the inner corner B.
    L = [(0, 20), (0, 30), (8, 30), (8, 18), (14, 18), (14, 8), (10, 8), (10, 14), (4, 14), (4, 20)]
    S = [(2, 21), (15, 7), (20, 14), (8, 32)]
    cases.append(('caution_fig9_and', [('A', L), ('B', S)]))
    S2 = [(2, 21), (13, 9), (16, 30), (9, 33)]
    cases.append(('caution_fig9_and_b', [('A', L), ('B', S2)]))
    # Improved Fig. 5 / caution Fig. 5: a star of thin bars through one pixel (O(n^2)
    # crossings inside one hot pixel).
    for n in (6, 12, 24):
        polys = [('A' if k % 2 == 0 else 'B', thin_bar(0, 0, math.pi * k / n + 0.01, 60, 2))
                 for k in range(n)]
        cases.append((f'star_{n}', polys))
    # Improved Fig. 12 / caution Fig. 4: long nearly-horizontal bundles crossing a fan.
    polys = [('A', rect(0, 2 * i, 200, 2 * i + 1)) for i in range(4)]
    polys += [('B', [(10 + 30 * j, -3), (12 + 30 * j, -3), (40 + 30 * j, 11), (38 + 30 * j, 11)])
              for j in range(5)]
    cases.append(('bundle_fan', polys))
    # Improved Fig. 11: a cruciform column of crossings, one per pixel row.
    polys = [('A', [(0, 0), (1, 0), (3, 40), (2, 40)])]
    polys += [('B', [(-5, 4 * k + 1), (6, 4 * k), (6, 4 * k + 1), (-5, 4 * k + 2)]) for k in range(9)]
    cases.append(('cruciform_column', polys))
    # Pixel corner grazing at vertex (10,10): lines x+y=19 (LL corner, contact),
    # x-y=1 (LR, no), y-x=1 (UL, no), x+y=21 (UR, no).
    vsq = rect(10, 10, 12, 12)
    for nm, tri in (('LL', [(0, 19), (19, 0), (0, 0)]), ('LR', [(1, 0), (21, 20), (30, 0)]),
                    ('UL', [(0, 1), (20, 21), (0, 30)]), ('UR', [(0, 21), (21, 0), (30, 30)])):
        cases.append((f'corner_{nm}', [('A', tri), ('B', vsq)]))
    # Tangency to the pixel sides (vertical/horizontal edges at x = k +- 1/2 cannot occur with
    # integer endpoints, so tangency means slanted edges touching a side at one point).
    cases.append(('tangent_sides', [('A', [(0, 0), (21, 1), (21, 3)]), ('B', rect(10, 0, 11, 2))]))
    # Rounding ties: crossings exactly at half-integers, positive and negative.
    cases.append(('ties_pos', [('A', [(0, 0), (3, 3), (0, 3)]), ('B', [(0, 3), (3, 0), (3, 3)])]))
    cases.append(('ties_neg', [('A', [(0, 0), (-3, -3), (0, -3)]), ('B', [(0, -3), (-3, 0), (-3, -3)])]))
    cases.append(('ties_mixed', [('A', [(-3, -1), (4, 2), (4, 6)]), ('B', [(-2, 3), (5, -4), (6, 5)])]))
    # T-junctions and collinear overlaps between operands, slanted.
    cases.append(('tjunction', [('A', [(0, 0), (10, 5), (0, 10)]), ('B', [(4, 2), (14, 2), (14, 12)])]))
    cases.append(('overlap_slanted', [('A', [(0, 0), (10, 5), (5, 15)]), ('B', [(2, 1), (8, 4), (20, 0)])]))
    cases.append(('overlap_same', [('A', [(0, 0), (10, 5), (5, 15)]), ('B', [(0, 0), (10, 5), (5, 15)])]))
    # Extreme coordinates: denominators near 2**62, |c| at K_SAFE.
    M = K_SAFE
    cases.append(('huge_coords', [('A', [(-M, -M), (M, M - 1), (-M, M)]),
                                  ('B', [(M, -M), (-M + 1, M), (M, M)])]))
    cases.append(('huge_den', [('A', [(-M, -M + 7), (M - 3, M), (-M + 2, M)]),
                               ('B', [(M, -M + 1), (-M + 5, M - 11), (M - 1, M)])]))
    return cases


def fuzz(seed, n, lo, hi, maxpolys=6):
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        polys = []
        for _ in range(rng.randint(2, maxpolys)):
            nv = rng.randint(3, 5)
            P = [(rng.randint(lo, hi), rng.randint(lo, hi)) for _ in range(nv)]
            if valid(P):
                polys.append((rng.choice('AB'), P))
        if any(l == 'A' for l, _ in polys) and any(l == 'B' for l, _ in polys):
            out.append((f'fuzz_{seed}_{len(out)}', polys))
    return out


def fuzz_ties(seed, n):
    """Random pairs of triangles kept only if some crossing has a half-integer coordinate."""
    from fractions import Fraction as Q
    from sr_ref import intersect
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        A = [(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(3)]
        B = [(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(3)]
        if not (valid(A) and valid(B)):
            continue
        tie = False
        for i in range(3):
            for j in range(3):
                for (x, y) in intersect((A[i], A[(i + 1) % 3]), (B[j], B[(j + 1) % 3])):
                    if Q(x).denominator == 2 or Q(y).denominator == 2:
                        tie = True
        if tie:
            out.append((f'ties_{seed}_{len(out)}', [('A', A), ('B', B)]))
    return out


def write_case(path, polys):
    with open(path, 'w') as f:
        for lay, P in polys:
            f.write(f'P {lay} {len(P)}\n')
            for x, y in P:
                f.write(f'{x} {y}\n')


def translate(polys, tx, ty):
    return [(l, [(x + tx, y + ty) for (x, y) in P]) for (l, P) in polys]
