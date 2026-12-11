"""Minimal GDSII writer (rectangles only, one cell) for the DRC regression; no third-party modules."""
import struct


def _rec(rt, dt, data=b''):
    return struct.pack('>HBB', 4 + len(data), rt, dt) + data


def _str(s):
    b = s.encode()
    return b + (b'\0' if len(b) % 2 else b'')


def _real8(v):
    # GDSII excess-64 base-16 real
    if v == 0:
        return b'\0' * 8
    sign = 0x80 if v < 0 else 0
    v = abs(v)
    e = 64
    while v >= 1:
        v /= 16.0; e += 1
    while v < 1.0 / 16:
        v *= 16.0; e -= 1
    m = int(round(v * (1 << 56)))
    return struct.pack('>B', sign | e) + m.to_bytes(7, 'big')


def write_gds(path, cell, shapes, dbu_um=0.001):
    """shapes: iterable of (layer, datatype, x1, y1, x2, y2) boxes or (layer, datatype, [(x, y), ...])
    polygons, in database units"""
    out = [_rec(0x00, 0x02, struct.pack('>h', 600)),
           _rec(0x01, 0x02, struct.pack('>12h', *([2026, 1, 1, 0, 0, 0] * 2))),
           _rec(0x02, 0x06, _str('DRCLIB')),
           _rec(0x03, 0x05, _real8(dbu_um) + _real8(dbu_um * 1e-6)),
           _rec(0x05, 0x02, struct.pack('>12h', *([2026, 1, 1, 0, 0, 0] * 2))),
           _rec(0x06, 0x06, _str(cell))]
    for sh in shapes:
        l, d = sh[0], sh[1]
        if len(sh) == 3:
            pts = list(sh[2]) + [sh[2][0]]
        else:
            x1, y1, x2, y2 = sh[2:]
            pts = [(x1, y1), (x2, y1), (x2, y2), (x1, y2), (x1, y1)]
        out.append(_rec(0x08, 0x00))
        out.append(_rec(0x0D, 0x02, struct.pack('>h', l)))
        out.append(_rec(0x0E, 0x02, struct.pack('>h', d)))
        out.append(_rec(0x10, 0x03, struct.pack('>%di' % (2 * len(pts)), *[c for p in pts for c in p])))
        out.append(_rec(0x11, 0x00))
    out += [_rec(0x07, 0x00), _rec(0x04, 0x00)]
    with open(path, 'wb') as f:
        f.write(b''.join(out))
