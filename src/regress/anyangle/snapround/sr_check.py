#!/usr/bin/env python3
# File   : sr_check.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: Executable validation of the engine's snap rounding (TrapSnapRound, via TRAPFIG.exe)
#          against Hershberger's definition and the Guibas-Marimont guarantees.
#
#   REF  the engine's fragments equal the brute-force reference (sr_ref.py) exactly
#   P1   every fragment lies within L-infinity distance 1/2 of an ursegment (Lemma 1)
#   P2   fragments meet only at common endpoints: no crossings, no partial overlaps
#   P3   every fragment endpoint is a hot pixel centre
#   P4   no hot pixel centre lies in the relative interior of a fragment (Lemma 3: an
#        ursegment is snapped through a hot pixel centre iff it contacts that pixel; this is
#        the property whose loss broke "relaxed" snap rounding in the cautionary tale)
#   P5   the order of ursegments along every integer vertical and horizontal line is
#        preserved, non-strictly (topological equivalence up to collapse)
#   P6   translating the input by an integer vector translates the fragments exactly
#
# Usage: sr_check.py [--exe ../../../TRAPFIG.exe] [--fuzz N] [--jobs J] [--keep DIR]
import argparse
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sr_cases  # noqa: E402
from sr_ref import parse_trapfig, snap_round, intersect, pixel_interval  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'TRAPFIG.exe'))


def run_trapfig(exe, polys, tmpdir, tag):
    path = os.path.join(tmpdir, tag + '.txt')
    sr_cases.write_case(path, polys)
    env = dict(os.environ, OMP_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='')   # no GPU init per run
    out = subprocess.run([exe, path], capture_output=True, text=True, env=env)
    if out.returncode != 0:
        raise RuntimeError(f'TRAPFIG failed on {tag}: {out.stderr.strip()[:300]}')
    return parse_trapfig(out.stdout.splitlines())


def closed_pixel_meets(c, seg):
    """Closed unit square around c meets seg (L-inf distance from c to seg <= 1/2)."""
    (x1, y1), (x2, y2) = seg
    t0, t1 = Q(0), Q(1)
    for s, d, cc in ((x1, x2 - x1, c[0]), (y1, y2 - y1, c[1])):
        lo, hi = Q(2 * cc - 1, 2), Q(2 * cc + 1, 2)
        if d == 0:
            if not (lo <= s <= hi):
                return False
            continue
        a, b = (lo - s) / d, (hi - s) / d
        if a > b:
            a, b = b, a
        t0, t1 = max(t0, a), min(t1, b)
    return t0 <= t1


def on_open_segment(c, a, b):
    """c lies strictly between a and b on segment ab."""
    if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) != 0:
        return False
    if c == a or c == b:
        return False
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def frag_list(F):
    out = []
    for k, m in F.items():
        out += [((k[0], k[1]), (k[2], k[3]))] * m
    return out


def check_props(E, F, hot, chains):
    errs = []
    frs = frag_list(F)
    segs = [(p, q) for (p, q, _) in E]
    # P1
    for (a, b) in frs:
        if not any(closed_pixel_meets(a, s) and closed_pixel_meets(b, s) for s in segs):
            errs.append(f'P1 fragment {a}-{b} not within 1/2 of any ursegment')
    # P2
    for i in range(len(frs)):
        a, b = frs[i]
        for j in range(i + 1, len(frs)):
            c, d = frs[j]
            if max(a[0], b[0]) < min(c[0], d[0]) or max(c[0], d[0]) < min(a[0], b[0]):
                continue
            if max(a[1], b[1]) < min(c[1], d[1]) or max(c[1], d[1]) < min(a[1], b[1]):
                continue
            if {a, b} == {c, d}:
                errs.append(f'P2 duplicate fragment {a}-{b}')
                continue
            ab = (a[0] - b[0]) * (c[1] - d[1]) - (a[1] - b[1]) * (c[0] - d[0])
            if ab == 0:
                if on_open_segment(c, a, b) or on_open_segment(d, a, b) or \
                   on_open_segment(a, c, d) or on_open_segment(b, c, d):
                    errs.append(f'P2 partial overlap {a}-{b} / {c}-{d}')
                continue
            for p in intersect((a, b), (c, d)):
                if p not in (a, b) or p not in (c, d):
                    errs.append(f'P2 fragments {a}-{b} and {c}-{d} meet at {p}')
    # P3, P4
    for (a, b) in frs:
        for p in (a, b):
            if p not in hot:
                errs.append(f'P3 endpoint {p} is not a hot pixel centre')
        lox, hix = min(a[0], b[0]), max(a[0], b[0])
        loy, hiy = min(a[1], b[1]), max(a[1], b[1])
        if (hix - lox + 1) * (hiy - loy + 1) <= 4 * len(hot):
            cand = ((x, y) for x in range(lox, hix + 1) for y in range(loy, hiy + 1) if (x, y) in hot)
        else:
            cand = (h for h in hot if lox <= h[0] <= hix and loy <= h[1] <= hiy)
        for h in cand:
            if on_open_segment(h, a, b):
                errs.append(f'P4 hot centre {h} inside fragment {a}-{b}')
    # P5 (on the reference chains, which equal the engine's fragments when REF passes)
    errs += order_check(segs, chains)
    return errs


def _range_at(poly, k, axis):
    """Range of the other coordinate where the polyline meets the line coord[axis] == k."""
    o = 1 - axis
    vals = []
    for a, b in zip(poly, poly[1:]):
        if min(a[axis], b[axis]) <= k <= max(a[axis], b[axis]):
            if a[axis] == b[axis]:
                vals += [Q(a[o]), Q(b[o])]
            else:
                t = Q(k - a[axis], b[axis] - a[axis])
                vals.append(a[o] + t * (b[o] - a[o]))
    return (min(vals), max(vals)) if vals else None


def order_check(segs, chains, limit=400):
    errs = []
    n = len(segs)
    for axis in (0, 1):
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                s, t = segs[i], segs[j]
                lo = max(min(s[0][axis], s[1][axis]), min(t[0][axis], t[1][axis]))
                hi = min(max(s[0][axis], s[1][axis]), max(t[0][axis], t[1][axis]))
                if hi - lo > limit:                 # sample long overlaps
                    ks = sorted(set([lo, hi] + [random.randint(lo, hi) for _ in range(40)]))
                else:
                    ks = range(lo, hi + 1)
                for k in ks:
                    rs, rt = _range_at(list(s), k, axis), _range_at(list(t), k, axis)
                    if rs is None or rt is None or rs[1] >= rt[0]:
                        continue                    # not strictly ordered s < t originally
                    cs, ct = _range_at(chains[i], k, axis), _range_at(chains[j], k, axis)
                    # compare where both rounded paths cross the line at one point; a path
                    # that runs along the line there (a collapsed piece through hot pixel
                    # centres on it) meets the other only at common hot pixel centres (P2)
                    if cs is None or ct is None or cs[0] != cs[1] or ct[0] != ct[1]:
                        continue
                    if cs[0] > ct[0]:
                        errs.append(f'P5 order of ursegments {i},{j} reversed on line '
                                    f'{"xy"[axis]}={k}: {cs} vs {ct}')
    return errs


def one_case(args):
    exe, name, polys, tmpdir, do_props, seed = args
    rng = random.Random(seed)
    try:
        E, F = run_trapfig(exe, polys, tmpdir, name)
        R, hot, chains = snap_round(E)
        errs = []
        oe, orf = F - R, R - F
        for k in oe:
            errs.append(f'REF engine-only fragment {k}')
        for k in orf:
            errs.append(f'REF reference-only fragment {k}')
        if do_props:
            errs += check_props(E, F, hot, chains)
        # P6: integer translation
        big = max(abs(c) for _, P in polys for p in P for c in p)
        room = sr_cases.K_SAFE - big
        if room > 0:
            tx, ty = rng.randint(-min(room, 10**6), min(room, 10**6)), rng.randint(-min(room, 10**6), min(room, 10**6))
            _, F2 = run_trapfig(exe, sr_cases.translate(polys, tx, ty), tmpdir, name + '_t')
            Fs = Counter({(k[0] + tx, k[1] + ty, k[2] + tx, k[3] + ty, k[4], k[5]): m for k, m in F.items()})
            if Fs != F2:
                errs.append(f'P6 translation by ({tx},{ty}) changes the fragments')
        st = dict(edges=len(E), hot=len(hot), frags=sum(F.values()))
        return name, errs, st
    except Exception as ex:                          # harness failure counts as failure
        return name, [f'HARNESS {ex}'], {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exe', default=EXE)
    ap.add_argument('--fuzz', type=int, default=10000, help='number of random cases')
    ap.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument('--seed', type=int, default=20261201)
    ap.add_argument('--keep', default=None, help='directory for the case files')
    a = ap.parse_args()
    tmpdir = a.keep or tempfile.mkdtemp(prefix='sr_check_')
    os.makedirs(tmpdir, exist_ok=True)

    cases = [(n, p, True) for n, p in sr_cases.deterministic()]
    nf = a.fuzz
    shares = [('dense', 0.40, 0, 8, 6), ('mid', 0.25, -50, 50, 6), ('large', 0.15, -10**6, 10**6, 8),
              ('huge', 0.05, -sr_cases.K_SAFE, sr_cases.K_SAFE, 4)]
    for k, (nm, frac, lo, hi, mp) in enumerate(shares):
        for n, p in sr_cases.fuzz(a.seed + k, int(nf * frac), lo, hi, mp):
            cases.append((f'{nm}_{n}', p, True))
    for n, p in sr_cases.fuzz_ties(a.seed + 99, nf - sum(int(nf * s[1]) for s in shares)):
        cases.append((n, p, True))

    work = [(a.exe, n, p, tmpdir, props, a.seed + i) for i, (n, p, props) in enumerate(cases)]
    fails = 0
    tot = Counter()
    with Pool(a.jobs) as pool:
        for name, errs, st in pool.imap_unordered(one_case, work, chunksize=8):
            tot.update(st)
            if errs:
                fails += 1
                print(f'FAIL {name}')
                for e in errs[:10]:
                    print('    ' + e)
            elif not name.startswith(('dense', 'mid', 'large', 'huge', 'ties')):
                print(f'PASS {name} {st}')
    print(f'== snapround: {len(cases) - fails}/{len(cases)} cases pass '
          f'(edges {tot["edges"]}, hot pixels {tot["hot"]}, fragments {tot["frags"]}) ==')
    sys.exit(min(fails, 125))


if __name__ == '__main__':
    main()
