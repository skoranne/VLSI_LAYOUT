# File   : mg_ref.py
# Purpose: OASIS files with MULTIGON records written, read and evaluated without any code of ours: the reference
#          of the tests here.  Format: db/multigon.hpp.  Curves are evaluated with scipy.
import struct
import zlib

import numpy as np
from scipy.interpolate import BPoly, BSpline

PLAIN, CURVES = b'%SEMI-OASIS\r\n', b'%SEMI-OASIS-CURVILINEAR\r\n'


class Bad(Exception):
    pass


# ------------------------------------------------------------------ writing
def uint(v):
    out = bytearray()
    while True:
        v, b = v >> 7, v & 127
        out.append(b | (128 if v else 0))
        if not v:
            return bytes(out)


def sint(v):
    return uint(abs(v) << 1 | (v < 0))


def nstr(s):
    return uint(len(s)) + s.encode()


def real(v):
    return bytes([7]) + struct.pack('<d', v)


def gdelta(x, y, octant=True):
    if octant and (x == 0 or y == 0 or abs(x) == abs(y)):
        d = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3, (1, 1): 4, (-1, 1): 5, (-1, -1): 6, (1, -1): 7, (0, 0): 0}
        return uint(max(abs(x), abs(y)) << 4 | d[int(np.sign(x)), int(np.sign(y))] << 1)
    return uint(abs(x) << 2 | (x < 0) << 1 | 1) + uint(abs(y) << 1 | (y < 0))


def points(p, kind=4):
    """Point list: 4 any direction, 5 the same with differences of differences, 2 / 3 / 0 where p allows."""
    d = np.diff(np.vstack([[0, 0], p]), axis=0)
    out = uint(kind) + uint(len(p))
    if kind == 4:
        return out + b''.join(gdelta(int(x), int(y)) for x, y in d)
    if kind == 5:
        return out + b''.join(gdelta(int(x), int(y), False) for x, y in np.diff(np.vstack([[0, 0], d]), axis=0))
    if kind == 2:
        return out + b''.join(uint(int(abs(x + y)) << 2 | (0 if x > 0 else 2 if x < 0 else 1 if y > 0 else 3)) for x, y in d)
    raise ValueError(kind)


def repetition(r):
    """r: list of offsets, the first (0, 0)."""
    return uint(10) + uint(len(r) - 2) + b''.join(gdelta(int(x), int(y)) for x, y in np.diff(np.array(r), axis=0))


def section(kind, pts, more=False, ratio=None, code=4):
    return bytes([(128 if more else 0) | kind << 4 | (8 if ratio is not None else 0)]) + (real(ratio) if ratio is not None else b'') + points(pts, code)


def perimeter(sections, more=False, x=None, y=None, rep=None):
    return (bytes([(128 if more else 0) | (64 if x is not None else 0) | (32 if y is not None else 0) | (16 if rep else 0)]) + sections
            + (sint(x) if x is not None else b'') + (sint(y) if y is not None else b'') + (repetition(rep) if rep else b''))


def multigon(perimeters, layer=None, dt=None, x=None, y=None, rep=None):
    return (bytes([35, (16 if x is not None else 0) | (8 if y is not None else 0) | (4 if rep else 0) | (2 if dt is not None else 0) | (1 if layer is not None else 0)])
            + (uint(layer) if layer is not None else b'') + (uint(dt) if dt is not None else b'') + perimeters
            + (sint(x) if x is not None else b'') + (sint(y) if y is not None else b'') + (repetition(rep) if rep else b''))


def cblock(b):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    z = c.compress(b) + c.flush()
    return bytes([34, 0]) + uint(len(b)) + uint(len(z)) + z


def oasis(cells, magic=CURVES, unit=1000):
    """cells: [(name, records)]."""
    b = magic + bytes([1]) + nstr('1.0') + uint(0) + uint(unit) + uint(0) + bytes(12)
    for name, body in cells:
        b += bytes([14]) + nstr(name) + body
    return b + bytes([2]) + uint(252) + bytes(252) + uint(0)


# ------------------------------------------------------------------ reading
class Stream:
    def __init__(s, b, at=0):
        s.b, s.at = b, at

    def byte(s):
        if s.at >= len(s.b):
            raise Bad('end of data')
        s.at += 1
        return s.b[s.at - 1]

    def uint(s):
        v = k = 0
        while True:
            c = s.byte()
            v |= (c & 127) << k
            k += 7
            if c < 128:
                return v

    def sint(s):
        v = s.uint()
        return -(v >> 1) if v & 1 else v >> 1

    def str(s):
        n = s.uint()
        s.at += n
        return s.b[s.at - n:s.at].decode('latin1')

    def real(s):
        t = s.uint()
        if t < 2:
            return (1, -1)[t] * s.uint()
        if t < 4:
            return (1, -1)[t - 2] / s.uint()
        if t < 6:
            a = s.uint()
            return (1, -1)[t - 4] * a / s.uint()
        n = 4 if t == 6 else 8
        s.at += n
        return struct.unpack('<f' if t == 6 else '<d', s.b[s.at - n:s.at])[0]

    def gdelta(s):
        v = s.uint()
        if v & 1:
            y = s.uint()
            return (-(v >> 2) if v & 2 else v >> 2), (-(y >> 1) if y & 1 else y >> 1)
        d = ((1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1))[v >> 1 & 7]
        return (v >> 4) * d[0], (v >> 4) * d[1]

    def points(s, closes):
        t, n = s.uint(), s.uint()
        if t in (0, 1):
            d = []
            for i in range(n):
                v = s.sint()
                d.append((v, 0) if (i + t) % 2 == 0 else (0, v))
            p = np.cumsum(d, 0)
            if closes:
                p = np.vstack([p, [0, p[-1][1]] if (n + t) % 2 == 0 else [p[-1][0], 0]])
            return p
        if t in (2, 3):
            m = 2 if t == 2 else 3
            dirs = ((1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1))
            d = [np.array(dirs[v & (1 << m) - 1]) * (v >> m) for v in (s.uint() for _ in range(n))]
            return np.cumsum(d, 0)
        d = np.array([s.gdelta() for _ in range(n)], dtype=np.int64).reshape(-1, 2)
        return np.cumsum(np.cumsum(d, 0) if t == 5 else d, 0)

    def repetition(s, last):
        t = s.uint()
        if t == 0:
            return last
        if t in (1, 8):
            c, r = s.uint() + 2, s.uint() + 2
            a, b = ((s.uint(), 0), (0, s.uint())) if t == 1 else (s.gdelta(), s.gdelta())
            return [(i * a[0] + j * b[0], i * a[1] + j * b[1]) for j in range(r) for i in range(c)]
        n = s.uint() + 2
        if t in (2, 3, 9):
            a = (s.uint(), 0) if t == 2 else (0, s.uint()) if t == 3 else s.gdelta()
            return [(i * a[0], i * a[1]) for i in range(n)]
        g = s.uint() if t in (5, 7, 11) else 1
        d = [(s.uint(), 0) if t in (4, 5) else (0, s.uint()) if t in (6, 7) else s.gdelta() for _ in range(n - 1)]
        return [(0, 0)] + [tuple(int(v) for v in q) for q in np.cumsum(np.array(d) * g, 0)]


def read(b):
    """{cell: {'shapes': [...], 'places': [...]}}; a shape is (layer, datatype, [offsets], [perimeters]) and a
    perimeter ([offsets], [(kind, ratio, points)]).  Records the tests do not need raise Bad."""
    if not b.startswith((PLAIN, CURVES)):
        raise Bad('magic')
    s = Stream(b, len(CURVES if b.startswith(CURVES) else PLAIN))
    names, cells, cur = {}, {}, [None]
    m = {}

    def xy(info, kx, ky, bx, by):
        for k, bit in ((kx, bx), (ky, by)):
            if info & bit:
                v = s.sint()
                m[k] = m[k] + v if m['rel'] else v
        return m[kx], m[ky]

    def run(s_):
        nonlocal s
        keep, s = s, s_
        auto = 0
        while s.at < len(s.b):
            r = s.byte()
            if r == 0:
                continue
            if r == 1:
                s.str(); m['unit'] = s.real()
                if s.uint() == 0:
                    for _ in range(12):
                        s.uint()
            elif r == 2:
                break
            elif r in (3, 4):
                n = s.str(); names[s.uint() if r == 4 else auto] = n; auto += 1
            elif r in (5, 6, 7, 8, 9, 10):
                s.str(); s.uint() if r % 2 == 0 else None
            elif r in (13, 14):
                cur[0] = cells.setdefault(s.uint() if r == 13 else s.str(), {'shapes': [], 'places': []})
                m.update(rel=False, gx=0, gy=0, px=0, py=0, tx=0, ty=0)
            elif r in (15, 16):
                m['rel'] = r == 16
            elif r in (17, 18):
                i = s.byte()
                if i & 128:
                    m['cell'] = s.uint() if i & 64 else s.str()
                mag = ang = None
                if r == 18:
                    mag = s.real() if i & 4 else 1
                    ang = s.real() if i & 2 else 0
                else:
                    mag, ang = 1, 90 * (i >> 1 & 3)
                x, y = xy(i, 'px', 'py', 32, 16)
                if i & 8:
                    m['rep'] = s.repetition(m.get('rep'))
                cur[0]['places'].append((m['cell'], x, y, mag, ang, i & 1, m['rep'] if i & 8 else [(0, 0)]))
            elif r == 35:
                i = s.byte()
                if i & 224:
                    raise Bad('reserved bits')
                if i & 1:
                    m['l'] = s.uint()
                if i & 2:
                    m['d'] = s.uint()
                ps, more = [], True
                while more:
                    k = s.byte()
                    more = k & 128
                    secs, nxt = [], True
                    while nxt:
                        c = s.byte()
                        nxt = c & 128
                        kind = c >> 4 & 7
                        if c & 8:
                            m['ratio'] = s.real()
                        secs.append((kind, m['ratio'] if kind == 2 else None, s.points(kind == 0 and not nxt and not secs)))
                    x = y = 0
                    if ps:
                        if k & 64:
                            m['mx'] = s.sint()
                        if k & 32:
                            m['my'] = s.sint()
                        x, y = m['mx'], m['my']
                    rep = s.repetition(None) if k & 16 else [(0, 0)]
                    ps.append(([(x + u, y + v) for u, v in rep], secs))
                x, y = xy(i, 'gx', 'gy', 16, 8)
                if i & 4:
                    m['rep'] = s.repetition(m.get('rep'))
                rep = m['rep'] if i & 4 else [(0, 0)]
                cur[0]['shapes'].append((m['l'], m['d'], [(x + u, y + v) for u, v in rep], ps))
            elif r == 28:
                i = s.byte()
                if i & 4:
                    s.uint() if i & 2 else s.str()
                if not i & 8:
                    n = i >> 4
                    for _ in range(s.uint() if n == 15 else n):
                        t = s.byte()
                        if t < 8:
                            s.at -= 1; s.real()
                        elif t in (8, 13, 14, 15):
                            s.uint()
                        elif t == 9:
                            s.sint()
                        else:
                            s.str()
            elif r == 29:
                pass
            elif r == 20:                                    # RECTANGLE: skipped
                i = s.byte()
                for k, bit in (('l', 1), ('d', 2), ('w', 64), ('h', 32)):
                    if i & bit:
                        m[k] = s.uint()
                xy(i, 'gx', 'gy', 16, 8)
                if i & 4:
                    m['rep'] = s.repetition(m.get('rep'))
            elif r == 19:                                    # TEXT: skipped
                i = s.byte()
                if i & 64:
                    s.uint() if i & 32 else s.str()
                for bit in (1, 2):
                    if i & bit:
                        s.uint()
                xy(i, 'tx', 'ty', 16, 8)
                if i & 4:
                    m['rep'] = s.repetition(m.get('rep'))
            elif r == 34:
                s.uint(); n = s.uint(); k = s.uint()
                z = zlib.decompress(s.b[s.at:s.at + k], -15)
                assert len(z) == n
                s.at += k
                run(Stream(z))
            else:
                raise Bad('record %d' % r)
        s = keep
    run(s)
    name = lambda k: names[k] if isinstance(k, int) else k
    return {name(k): {'shapes': c['shapes'], 'places': [(name(p[0]),) + p[1:] for p in c['places']]} for k, c in cells.items()}


# ------------------------------------------------------------------ evaluation
def unit(v):
    return v / np.hypot(*v)


def beziers(p):
    """k x 2 control points, k = 3 n + 1 -> n x 4 x 2."""
    return np.stack([p[i:i + 4] for i in range(0, len(p) - 1, 3)])


def pieces(secs):
    """The curves of a perimeter from its start: [f(u), u in 0..1 -> points], and how many spans each has."""
    out, o, sole = [], np.zeros(2), len(secs) == 1
    abs_ = []
    for kind, ratio, p in secs:
        v = np.vstack([[0, 0], p]).astype(float) + o
        if sole and kind != 4:
            v = np.vstack([v, v[:1]])
        abs_.append(v)
        o = v[-1]
    for i, (kind, ratio, _) in enumerate(secs):
        v = abs_[i]
        if kind == 0:
            for a, b in zip(v[:-1], v[1:]):
                out.append((lambda u, a=a, b=b: a + np.outer(u, b - a), 1))
        elif kind in (1, 2):
            if kind == 2:
                t = [None] * len(v)
                for k in range(1, len(v) - 1):
                    t[k] = unit(v[k + 1] - v[k - 1])
                if sole:
                    t[0] = t[-1] = unit(v[1] - v[-2])
                else:
                    a, b = abs_[i - 1], abs_[(i + 1) % len(secs)]
                    t[0] = unit(v[1] - a[-2]) if secs[i - 1][0] == 2 else unit(a[-1] - a[-2])
                    t[-1] = unit(b[1] - v[-2]) if secs[(i + 1) % len(secs)][0] == 2 else unit(b[1] - b[0])
                q = [v[0]]
                for k in range(len(v) - 1):
                    d = ratio * np.hypot(*(v[k + 1] - v[k]))
                    q += [np.floor(v[k] + d * t[k] + 0.5), np.floor(v[k + 1] - d * t[k + 1] + 0.5), v[k + 1]]
                v = np.array(q)
            b = beziers(v)
            f = BPoly(b.transpose(1, 0, 2), np.arange(len(b) + 1.0))
            out.append((lambda u, f=f, n=len(b): f(u * n), len(b)))
        elif kind == 3:
            k = min(3, len(v) - 1)
            n = len(v) - k
            f = BSpline(np.concatenate([[0] * k, np.arange(n + 1), [n] * k]).astype(float), v, k)
            out.append((lambda u, f=f, n=n: f(u * n), n))
        else:
            n = len(v)
            w = np.vstack([v[-1:], v, v[:2]])
            f = BSpline(np.arange(-3, n + 4.0), w, 3)
            out.append((lambda u, f=f, n=n: f(u * n), n))
    return out


def ring(secs, per_span=16):
    """Points on the closed boundary, per_span per curve span (lines: their corners)."""
    out = []
    for f, n in pieces(secs):
        a = f(np.arange(n * per_span) / (n * per_span))
        out.append(a)
    return np.vstack(out)


def area(r):
    x, y = r.T
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def flat(cells, top, at=lambda p: p, per_span=16):
    """[(layer, datatype, exterior ring, [hole rings])] of a cell with everything below it."""
    out = []
    for l, d, offs, ps in cells[top]['shapes']:
        rings = [(o, ring(secs, per_span)) for o, secs in ps]
        for x, y in offs:
            put = [at(r + [u + x, v + y]) for o, r in rings for u, v in o]
            out.append((l, d, put[0], put[1:]))
    for c, x, y, mag, ang, flip, rep in cells[top]['places']:
        t = np.radians(ang)
        a = mag * np.round(np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]), 15) @ np.diag([1, -1 if flip else 1])
        for u, v in rep:
            out += flat(cells, c, lambda p, u=u, v=v: at(p @ a.T + [x + u, y + v]), per_span)
    return out
