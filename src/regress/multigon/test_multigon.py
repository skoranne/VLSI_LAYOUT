#!/usr/bin/env python3
# File   : test_multigon.py
# Purpose: MULTIGON records through db_multigon against mg_ref.py, which shares no code with it.
#   test_multigon.py OUT [--tool db_multigon] [--opc opc-studio/src]
#   1. random files with every section type, holes, repetitions, modal variables, CBLOCKs: --dump gives them back
#   2. the same files written again by db_multigon: mg_ref.read finds the same shapes
#   3. records that the format forbids are refused, and no truncated or damaged file crashes the reader
#   4. OUT/case*.json: outlines computed with scipy, for kl_multigon.py to compare with the flattened files
#   5. with --opc: opc-studio reads the files as we do, and we read what it writes
import argparse
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import mg_ref as R

ap = argparse.ArgumentParser()
ap.add_argument('out'); ap.add_argument('--tool', default='db_multigon'); ap.add_argument('--opc')
A = ap.parse_args()
fails = 0


def check(name, ok, note=''):
    global fails
    fails += not ok
    print('[%s] %s%s' % ('PASS' if ok else 'FAIL', name, ' ' + note if note else ''))


def tool(*a):
    return subprocess.run([A.tool, *map(str, a)], capture_output=True, text=True, timeout=60)


# ------------------------------------------------------------------ random shapes
def star(rng, n, r, wobble=0.25):
    t = 2 * np.pi * (np.arange(n) + rng.uniform(-0.2, 0.2, n)) / n
    q = r * (1 + wobble * rng.uniform(-1, 1, n))
    return np.round(np.stack([q * np.cos(t), q * np.sin(t)], 1)).astype(int)


def sole(rng, kind, n, r):
    """(start, sections) of a closed contour about the origin."""
    p = star(rng, n, r)
    if kind == 1:                                            # smooth cubic Beziers through the points
        q = np.vstack([p[-1], p, p[:2]])
        t = (q[2:] - q[:-2])[:n + 1] / 6
        w = []
        for i in range(n):
            w += [p[i] + t[i], p[(i + 1) % n] - t[i + 1], p[(i + 1) % n]]
        p = np.vstack([p[:1], np.round(np.array(w[:-1])).astype(int)])
    return p[0], [(kind, 0.25 + 0.125 * int(rng.integers(0, 3)) if kind == 2 else None, p[1:] - p[0])]


def mixed(rng, r):
    """Sections of different types one after the other; every one turns a part of the circle."""
    kinds = [int(k) for k in rng.integers(0, 4, rng.integers(2, 6))]
    n = 9 * len(kinds)
    p = star(rng, n, r, 0.1)
    out = []
    for i, k in enumerate(kinds):
        v = np.vstack([p[9 * i:9 * i + 9], p[(9 * i + 9) % n]])
        out.append((k, 0.375 if k == 2 else None, v[1:] - v[0]))
    return p[0], out


def case(seed, opc=False):
    """[(name, [shape])] and the bytes of the file.  Shapes as in mg_ref.read."""
    rng = np.random.default_rng(seed)
    cells, code = [], []
    for c in range(2):
        shapes, body, m, buf, compress = [], b'', {'gx': 0, 'gy': 0}, b'', bool(rng.integers(0, 2))
        rel = False
        for k in range(14):
            l, d = int(rng.integers(1, 3)), int(rng.integers(0, 2))
            pitch, r = 6000, 1000
            x, y = int(k % 4 * 4 * pitch + 1000 * c), int(k // 4 * 4 * pitch)
            kind = k % 6
            start, secs = sole(rng, kind, int(rng.integers(6, 14)), r) if kind < 5 else mixed(rng, r)
            x += int(start[0]); y += int(start[1])
            ps = [([(0, 0)], secs)]
            enc = [(secs, None, None, None)]
            for h in range(int(rng.integers(0, 3))):
                hs, hsec = sole(rng, int(rng.integers(0, 5)), int(rng.integers(6, 9)), 60)
                rep = [(0, 0), (260, 0), (260, 240)] if rng.integers(0, 2) else [(0, 0)]
                hx, hy = [int(v) for v in hs - start + [-200 + 40 * h, -250 + 420 * h]]
                if h and rng.integers(0, 2):                  # the x-offset of the hole before
                    hx = m['mx']
                hdx = None if m.get('mx') == hx else hx
                hdy = None if m.get('my') == hy else hy
                m['mx'], m['my'] = hx, hy
                ps.append(([(hx + u, hy + v) for u, v in rep], hsec))
                enc.append((hsec, hdx, hdy, rep if len(rep) > 1 else None))
            b = b''
            for i, (ss, hx, hy, rep) in enumerate(enc):
                s = b''
                for j, (t, ratio, p) in enumerate(ss):
                    give = None
                    if t == 2 and m.get('ratio') != ratio:
                        m['ratio'] = give = ratio
                    s += R.section(t, p, j + 1 < len(ss), give, 4 if opc else int(rng.choice([4, 5])))
                b += R.perimeter(s, i + 1 < len(enc), hx, hy, rep)
            rep = [(0, 0), (pitch, 0), (pitch, pitch), (2 * pitch, 2 * pitch)][:int(rng.integers(1, 5))]
            if rng.integers(0, 4) == 0 and not opc:
                rel = not rel
                buf += bytes([16 if rel else 15])
            px = None if m['gx'] == x and not rel else (x - m['gx'] if rel else x)
            py = None if m['gy'] == y else (y - m['gy'] if rel else y)
            m['gx'], m['gy'] = x, y
            buf += R.multigon(b, None if m.get('l') == l else l, None if m.get('d') == d else d, px, py, rep if len(rep) > 1 else None)
            m['l'], m['d'] = l, d
            shapes.append((l, d, [(x + u, y + v) for u, v in rep], ps))
            if rng.integers(0, 3) == 0:
                body += R.cblock(buf) if compress else buf
                buf = b''
        cells.append(('C%d' % c, shapes))
        code.append(('C%d' % c, body + buf))
    return cells, R.oasis(code)


def plain(shapes):
    """Comparable form; offsets as a sorted list (a writer may start a repetition anywhere)."""
    t = lambda a: tuple(tuple(int(v) for v in q) for q in a)
    return sorted((l, d, tuple(sorted(t(o))), tuple((t(sorted(t(u))), tuple((k, r, t(p)) for k, r, p in s)) for u, s in ps)) for l, d, o, ps in shapes)


def dump(path):
    r = tool(path, '--dump')
    out, cur = {}, None
    for line in r.stdout.splitlines():
        w = line.split()
        pairs = lambda a: [(int(a[i]), int(a[i + 1])) for i in range(0, len(a), 2)]
        if w[0] == 'CELL':
            cur = out.setdefault(w[1], [])
        elif w[0] == 'MULTIGON':
            x, y = int(w[3]), int(w[4])
            cur.append((int(w[1]), int(w[2]), [(x + u, y + v) for u, v in pairs(w[6:])], []))
        else:
            q = line.split(' SECTION ')
            h = q[0].split()
            x, y = int(h[1]), int(h[2])
            secs = []
            for s in q[1:]:
                f = s.split()
                secs.append((int(f[0]), float(f[1]) if f[0] == '2' else None, pairs(f[2:])))
            cur[-1][3].append(([(x + u, y + v) for u, v in pairs(h[4:])], secs))
    return out, r


def one(seed):
    cells, b = case(seed)
    path = '%s/case%d.oas' % (A.out, seed)
    open(path, 'wb').write(b)
    want = {n: plain(s) for n, s in cells}
    bad = []
    if {n: plain(c['shapes']) for n, c in R.read(b).items()} != want:
        bad.append('mg_ref cannot read its own file')
    got, r = dump(path)
    if {n: plain(s) for n, s in got.items()} != want:
        bad.append('--dump differs ' + r.stderr)
    r = tool(path, path[:-4] + '_copy.oas')
    if r.returncode:
        bad.append('copy: ' + r.stderr)
    else:
        c = R.read(open(path[:-4] + '_copy.oas', 'rb').read())
        if {n: plain(s['shapes']) for n, s in c.items()} != want:
            bad.append('the copy differs')
    r = tool(path, path[:-4] + '_flat.oas', '--flatten')
    if r.returncode:
        bad.append('flatten: ' + r.stderr)
    ref = []
    for n, _ in cells:
        for l, d, ext, holes in R.flat({k: {'shapes': s, 'places': []} for k, s in cells}, n, per_span=80):
            ref.append([n, l, d] + [np.round(10 * v).astype(int).tolist() for v in [ext] + holes])
    json.dump(ref, open(path[:-4] + '.json', 'w'))
    return bad, sum(len(s) for _, s in cells)


# ------------------------------------------------------------------ records that must be refused
sq = np.array([(1000, 0), (1000, 1000), (0, 1000)])
bz = np.array([(300, 0), (700, 0), (1000, 0), (1000, 500), (500, 1000)])
S, P, M = R.section, R.perimeter, R.multigon


def rec(perims, **k):
    return M(perims, 1, 0, 0, 0, **k)


bent = [(2, 0.3, np.array([(1000, 0), (2000, 0), (1500, 0)])), (0, None, np.array([(0, 500), (-1500, 0)]))]
BAD = {
    'reserved bits of the record': bytes([35, 0x3b]) + rec(P(S(0, sq)))[2:],
    'reserved bits of a perimeter': bytes([35, 27, 1, 0, 1]) + S(0, sq) + bytes(2),
    'reserved bits of a section': bytes([35, 27, 1, 0, 0, 1]) + S(0, sq)[1:] + bytes(2),
    'exterior with an offset': rec(P(S(0, sq), x=5)),
    'exterior with a repetition': rec(P(S(0, sq), rep=[(0, 0), (5000, 0)])),
    'section type 5': rec(P(S(5, sq))),
    'section type 7': rec(P(S(7, sq))),
    'ratio for lines': rec(P(S(0, sq, ratio=0.3))),
    'ratio undefined': rec(P(S(2, sq))),
    'ratio zero': rec(P(S(2, sq, ratio=0.0))),
    'ratio not a number': rec(P(S(2, sq, ratio=float('nan')))),
    'Bezier, only section, 3 n points': rec(P(S(1, np.vstack([bz, [(0, 500)]])))),
    'Bezier, one of two sections, 3 n - 1 points': rec(P(S(1, bz, more=True) + S(0, np.array([(0, -500), (-500, -1000)])))),
    'two sections that do not close': rec(P(S(0, sq, more=True) + S(0, sq))),
    'periodic B-spline beside lines': rec(P(S(4, sq, more=True) + S(0, np.array([(0, -500), (0, -1000)])))),
    'one line': rec(P(S(0, sq[:1]))),
    'implicit Bezier with equal points': rec(P(S(2, np.array([(1000, 0), (1000, 0), (1000, 1000)]), ratio=0.3))),
    'implicit Bezier that turns back': rec(P(S(2, bent[0][2], more=True, ratio=0.3) + S(0, bent[1][2]))),
    'hole without a defined offset': rec(P(S(0, sq), more=True) + P(S(0, sq // 10))),
    'hole with repetition type 0': rec(P(S(0, sq), more=True) + bytes([0x70]) + S(0, sq // 10) + R.sint(5) + R.sint(5) + bytes(1)),
    'huge coordinate': rec(P(S(0, np.array([(1 << 45, 0), (0, 1000)])))),
}
GOOD = {
    'control': rec(P(S(0, sq))),
    'list with an implied vertex': rec(P(bytes([0]) + bytes([0, 2]) + R.sint(1000) + R.sint(800))),
    'three control points, only section': rec(P(S(3, sq[:2]))),
    'hole with modal offsets': rec(P(S(0, sq * 10), more=True) + P(S(0, sq), more=True, x=100, y=100) + P(S(0, sq), y=4000)),
}


def refuse(kv):
    i, (name, body) = kv
    p = '%s/bad%d.oas' % (A.out, i)
    open(p, 'wb').write(R.oasis([('A', body)]))
    return name, tool(p), tool(p, p[:-4] + '_f.oas', '--flatten')


def damaged(b, i):
    p = '%s/cut%d.oas' % (A.out, i % 64)
    out = []
    for q in b:
        open(p, 'wb').write(q)
        r = tool(p, '%s/cut%d_f.oas' % (A.out, i % 64), '--flatten')
        if r.returncode not in (0, 1) or 'terminate' in r.stderr:
            out.append((len(q), r.returncode, r.stderr[-200:]))
    return out


def opc():
    sys.path.insert(0, A.opc)
    from opc_studio.core.parser import parse_oasis
    from opc_studio.core import write_oasis
    n, bad = 0, []
    for seed in range(4):
        p = '%s/opc%d' % (A.out, seed)
        open(p + '.oas', 'wb').write(case(seed, True)[1])       # not: point list 5 (it reads single deltas), XYRELATIVE (it writes absolute values)
        tool(p + '.oas', p + '_copy.oas')
        want = {c: plain(s['shapes']) for c, s in R.read(open(p + '.oas', 'rb').read()).items()}
        for f in (p + '.oas', p + '_copy.oas'):
            o = parse_oasis(f, strict=False, validate_checksum=False)   # it refuses file properties, and leaves the magic out of the CRC
            got, names = {}, sorted(want)                   # it leaves names by number unresolved
            for c, cell in o.cells.items():
                out = []
                for g in cell.body:
                    if type(g).__name__ != 'Multigon':
                        continue
                    off = lambda r: [(0, 0)] if r is None else [tuple(map(int, v)) for v in r.expand_offsets()]
                    ps = [([(q.x_offset + u, q.y_offset + v) for u, v in off(q.repetition)], [(s.type_code, s.ratio, s.points) for s in q.sections]) for q in g.perimeters]
                    out.append((g.layer, g.datatype, [(g.x + u, g.y + v) for u, v in off(g.repetition)], ps))
                    n += 1
                got[cell.name or names[cell.refnum]] = plain(out)
            if got != want:
                bad.append(f + ': read differs')
            if f.endswith('_copy.oas'):
                continue
            write_oasis(o, p + '_opc.oas')
            d, r = dump(p + '_opc.oas')
            if {c: plain(s) for c, s in d.items()} != want:
                bad.append('we read %s_opc.oas differently %s' % (p, r.stderr))
    check('opc-studio: %d shapes read both ways' % n, n > 0 and not bad, '; '.join(bad))


with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(one, range(12)))
    check('random files: dump, copy, flatten', not any(b for b, _ in res), '%d shapes %s' % (sum(n for _, n in res), [b for b, _ in res if b]))
    for name, a, b in ex.map(refuse, enumerate(BAD.items())):
        if a.returncode != 1 or b.returncode != 1 or not a.stderr:
            check('refused: ' + name, False, a.stdout + a.stderr + b.stderr)
    check('forbidden records refused', True, '%d kinds' % len(BAD))
    for name, a, b in ex.map(refuse, ((100 + i, kv) for i, kv in enumerate(GOOD.items()))):
        check('accepted: ' + name, a.returncode == 0 and b.returncode == 0 and 'multigons=1' in a.stdout, a.stderr)
    rng = np.random.default_rng(5)
    b = case(1)[1]
    files = [b[:int(k)] for k in rng.integers(26, len(b), 100)]
    for k in rng.integers(40, len(b) - 256, 200):
        q = bytearray(b); q[int(k)] = int(rng.integers(0, 256)); files.append(bytes(q))
    out = sum(ex.map(damaged, [files[i::16] for i in range(16)], range(16)), [])
    check('damaged files: no crash', not out, '%d files %s' % (len(files), out[:3]))
if A.opc:
    opc()
print('== multigon: %d failure(s) ==' % fails)
sys.exit(min(fails, 100))
