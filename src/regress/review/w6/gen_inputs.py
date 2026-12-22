#!/usr/bin/env python3
"""Inputs of the w6 regressions: w6.gds (and the cell-view file cell.oas), written record by record
so that no layout tool is needed.  1 dbu = 1 nm."""
import struct
import sys


def rec(t, d, b=b""):
    return struct.pack(">HBB", 4 + len(b), t, d) + b


def text(s):
    b = s.encode()
    return b + (b"\0" if len(b) % 2 else b"")


def real8(v):
    e = 0
    while v >= 1:
        v /= 16
        e += 1
    while v < 1 / 16:
        v *= 16
        e -= 1
    return bytes([64 + e]) + int(v * 2**56).to_bytes(7, "big")


def poly(layer, pts):
    pts = pts + [pts[0]]
    return (rec(8, 0) + rec(13, 2, struct.pack(">h", layer)) + rec(14, 2, struct.pack(">h", 0))
            + rec(16, 3, b"".join(struct.pack(">ii", *p) for p in pts)) + rec(17, 0))


def box(layer, x1, y1, x2, y2):
    return poly(layer, [(x1, y1), (x1, y2), (x2, y2), (x2, y1)])


def sref(name, x, y):
    return rec(10, 0) + rec(18, 6, text(name)) + rec(16, 3, struct.pack(">ii", x, y)) + rec(17, 0)


def library(cells):
    out = (rec(0, 2, struct.pack(">h", 600)) + rec(1, 2, b"\0\1" * 12) + rec(2, 6, text("W6"))
           + rec(3, 5, real8(1e-3) + real8(1e-9)))
    for name, body in cells:
        out += rec(5, 2, b"\0\1" * 12) + rec(6, 6, text(name)) + body + rec(7, 0)
    return out + rec(4, 0)


# --- minimal OASIS (uncompressed, no tables): a hierarchical file for the hierarchical engine
def uint(v):
    out = b""
    while v > 127:
        out += bytes([v & 127 | 128])
        v >>= 7
    return out + bytes([v])


def sint(v):
    return uint(-v << 1 | 1 if v < 0 else v << 1)


def ostr(s):
    return uint(len(s)) + s.encode()


def oas_rect(layer, x1, y1, x2, y2):
    return b"\x14\x7b" + uint(layer) + uint(0) + uint(x2 - x1) + uint(y2 - y1) + sint(x1) + sint(y1)


def oas_place(name, x, y):
    return b"\x11\xb0" + ostr(name) + sint(x) + sint(y)


def oas_file(cells):
    out = b"%SEMI-OASIS\r\n" + b"\x01" + ostr("1.0") + uint(0) + uint(1000) + uint(0) + uint(0) * 12
    for name, body in cells:
        out += b"\x0e" + ostr(name) + body
    return out + b"\x02" + uint(252) + b"\0" * 252 + b"\0"


def main():
    top = (poly(1, [(0, 0), (3000, 7000), (9000, 1000)])          # any-angle
           + box(2, 20000, 20000, 21000, 21000) + box(3, 20000, 20000, 21000, 21000)
           + box(4, 1000, 2000, 4000, 3000)                        # asymmetric: transforms
           + box(6, 1500, 2200, 1600, 2300)                        # inside 4
           + box(7, 0, 0, 3, 3))                                   # finer than any grid
    open("w6.gds", "wb").write(library([("TOP", top)]))
    leaf = oas_rect(2, 0, 0, 1000, 1000) + oas_rect(3, 500, 0, 1500, 1000)
    open("cell.oas", "wb").write(oas_file(
        [("LEAF", leaf), ("TOP", oas_place("LEAF", 0, 0) + oas_place("LEAF", 5000, 0))]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
