#!/usr/bin/env python3
# File   : sr_ref.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Brute-force exact reference of snap rounding as defined by Hershberger
#          ("Improved output-sensitive snap rounding", DCG 39, 2008, Sect. 1; "Snap rounding:
#          a cautionary tale", SoCG 2025, Sect. 2), written independently of the engine:
#
#   * pixels are unit squares centred on integer points, closed on their left and bottom
#     sides and open on their right and top sides;
#   * every pixel containing a vertex of the ursegment arrangement (an endpoint or an
#     intersection point) is hot; the pixel containing point r has centre floor(r + 1/2);
#   * every ursegment is replaced by the polygonal path through the centres of the hot pixels
#     it intersects, in the order it meets them;
#   * coincident rounded pieces are one piece (windings add; pieces whose winding becomes 0
#     annihilate).
#
# The ursegments are the oriented, non-horizontal polygon edges that the engine builds
# (TRAPFIG 'E' records): the winding of a point is defined by those edges alone, so they are
# the arrangement that determines every Boolean result. All arithmetic is in Fractions.
#
# The half-open pixel test is done differently from the engine (exact_predicates.f90 uses a
# closed Liang-Barsky clip plus a point test): here every coordinate constraint becomes a
# parameter interval with open/closed ends, and the intersection is tested for emptiness.
#
# Usage as a script:  sr_ref.py trapfig_output.txt   -> exit 0 iff F == reference
from fractions import Fraction as Q
from collections import Counter
import math
import sys

HALF = Q(1, 2)


def rnd(v):
    """round(r) = floor(r + 1/2) for a rational r."""
    return math.floor(v + HALF)


# ---- parameter intervals with open/closed ends: (lo, lo_closed, hi, hi_closed)
def _cap(a, b):
    lo, lc = (a[0], a[1]) if (a[0] > b[0] or (a[0] == b[0] and not a[1])) else (b[0], b[1])
    hi, hc = (a[2], a[3]) if (a[2] < b[2] or (a[2] == b[2] and not a[3])) else (b[2], b[3])
    return (lo, lc, hi, hc)


def _empty(iv):
    lo, lc, hi, hc = iv
    return lo > hi or (lo == hi and not (lc and hc))


def _coord_iv(s, d, lo, hi):
    """Parameters t in [0,1] with lo <= s + t d < hi, as an interval (or None if empty)."""
    if d == 0:
        return (Q(0), True, Q(1), True) if lo <= s < hi else None
    a = Q(lo - s) / d          # s + t d == lo
    b = Q(hi - s) / d          # s + t d == hi
    if d > 0:
        return (a, True, b, False)
    return (b, False, a, True)


def pixel_interval(px, py, seg):
    """Parameter interval of the ursegment inside the half-open pixel of (px, py), or None."""
    (x1, y1), (x2, y2) = seg
    iv = (Q(0), True, Q(1), True)
    for s, d, c in ((x1, x2 - x1, px), (y1, y2 - y1, py)):
        cv = _coord_iv(Q(s), Q(d), c - HALF, c + HALF)
        if cv is None:
            return None
        iv = _cap(iv, cv)
        if _empty(iv):
            return None
    return iv


def intersect(s, t):
    """The intersection of two closed segments: [] or [point] or [p, q] (overlap ends)."""
    (ax, ay), (bx, by) = s
    (cx, cy), (dx, dy) = t
    rx, ry, sx, sy = bx - ax, by - ay, dx - cx, dy - cy
    den = rx * sy - ry * sx
    if den != 0:
        tn = (cx - ax) * sy - (cy - ay) * sx
        un = (cx - ax) * ry - (cy - ay) * rx
        tt, uu = Q(tn, den), Q(un, den)
        if 0 <= tt <= 1 and 0 <= uu <= 1:
            return [(ax + tt * rx, ay + tt * ry)]
        return []
    if (cx - ax) * ry - (cy - ay) * rx != 0:
        return []                                  # parallel, not collinear
    # collinear: the arrangement vertices of an overlap are endpoints (already hot)
    return []


def hot_pixels(segs):
    hot = set()
    for (p, q) in segs:
        hot.add(p); hot.add(q)
    for i in range(len(segs)):
        for j in range(i + 1, len(segs)):
            for (x, y) in intersect(segs[i], segs[j]):
                hot.add((rnd(x), rnd(y)))
    return hot


def chain(seg, hot):
    """Hot pixel centres met by seg, in order along seg. Pixels are disjoint, so their
    parameter intervals are disjoint; two of them can share a lower end only when one is the
    single closed point [t, t] (a lower-left corner contact) and the other starts just after
    it, open at t, so a closed lower end sorts first."""
    (x1, y1), (x2, y2) = seg
    lox, hix = min(x1, x2) - 1, max(x1, x2) + 1
    loy, hiy = min(y1, y2) - 1, max(y1, y2) + 1
    hits = []
    for (hx, hy) in hot:
        if not (lox <= hx <= hix and loy <= hy <= hiy):
            continue
        iv = pixel_interval(hx, hy, seg)
        if iv is not None:
            hits.append((iv[0], 0 if iv[1] else 1, (hx, hy)))
    hits.sort()
    return [c for _, _, c in hits]


def snap_round(edges):
    """edges: list of ((x1,y1),(x2,y2),(wa,wb)) with y1 < y2.
    Returns (fragments Counter keyed by (x1,y1,x2,y2,wa,wb), hot set, chains)."""
    segs = [(p, q) for (p, q, _) in edges]
    hot = hot_pixels(segs)
    acc = {}
    chains = []
    for (p, q, w) in edges:
        ch = chain((p, q), hot)
        assert ch[0] == p and ch[-1] == q, 'endpoint pixels must be first and last'
        chains.append(ch)
        for a, b in zip(ch, ch[1:]):
            if a[1] == b[1]:
                key = (min(a[0], b[0]), a[1], max(a[0], b[0]), b[1])
                acc.setdefault(key, None)          # horizontal: geometry only, w = 0
            else:
                key = (a[0], a[1], b[0], b[1])
                assert b[1] > a[1], 'chains of upward edges are monotone in y'
                old = acc.get(key)
                acc[key] = (w[0] + (old[0] if old else 0), w[1] + (old[1] if old else 0))
    frags = Counter()
    for key, w in acc.items():
        if w is None:
            frags[key + (0, 0)] += 1
        elif w != (0, 0):
            frags[key + w] += 1
    return frags, hot, chains


def parse_trapfig(lines):
    E, F = [], Counter()
    for ln in lines:
        f = ln.split()
        if not f:
            continue
        if f[0] == 'E':
            v = list(map(int, f[1:7]))
            E.append(((v[0], v[1]), (v[2], v[3]), (v[4], v[5])))
        elif f[0] == 'F':
            F[tuple(map(int, f[1:7]))] += 1
    return E, F


def compare(E, F):
    R, hot, chains = snap_round(E)
    only_eng = F - R
    only_ref = R - F
    return R, hot, chains, only_eng, only_ref


if __name__ == '__main__':
    E, F = parse_trapfig(open(sys.argv[1]))
    R, hot, chains, oe, orf = compare(E, F)
    print(f'edges {len(E)} hot {len(hot)} frags engine {sum(F.values())} ref {sum(R.values())}')
    for k in oe:
        print('ENGINE-ONLY', *k)
    for k in orf:
        print('REF-ONLY', *k)
    sys.exit(0 if not oe and not orf else 1)
