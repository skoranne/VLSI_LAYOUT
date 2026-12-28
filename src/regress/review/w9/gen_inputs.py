#!/usr/bin/env python3
"""One hierarchical layout in microns, written as GDSII with several database units (no layout tool
needed): uN.gds with N units per micron, offN.gds with one point off the 1000 grid, x.dxf."""
import os
import struct
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "w6"))
import gen_inputs as g6


def library(units, cells):
    out = (g6.rec(0, 2, struct.pack(">h", 600)) + g6.rec(1, 2, b"\0\1" * 12) + g6.rec(2, 6, g6.text("W9"))
           + g6.rec(3, 5, g6.real8(1.0 / units) + g6.real8(1e-6 / units)))
    for name, body in cells:
        out += g6.rec(5, 2, b"\0\1" * 12) + g6.rec(6, 6, g6.text(name)) + body + g6.rec(7, 0)
    return out + g6.rec(4, 0)


def xy(pts):
    return g6.rec(16, 3, b"".join(struct.pack(">ii", *p) for p in pts))


def path(layer, w, pts):
    return (g6.rec(9, 0) + g6.rec(13, 2, struct.pack(">h", layer)) + g6.rec(14, 2, struct.pack(">h", 0))
            + g6.rec(33, 2, struct.pack(">h", 2)) + g6.rec(15, 3, struct.pack(">i", w)) + xy(pts) + g6.rec(17, 0))


def place(name, pts, angle=0, mirror=False, cols=1, rows=1):
    out = g6.rec(11 if cols * rows > 1 else 10, 0) + g6.rec(18, 6, g6.text(name))
    out += g6.rec(26, 1, struct.pack(">H", 0x8000 if mirror else 0))
    if angle:
        out += g6.rec(28, 5, g6.real8(float(angle)))
    if cols * rows > 1:
        out += g6.rec(19, 2, struct.pack(">hh", cols, rows))
    return out + xy(pts) + g6.rec(17, 0)


def layout(units, off=False):
    def u(v):                                                    # nm -> database units
        assert v * units % 1000 == 0
        return v * units // 1000

    def p(*a):
        return [(u(x), u(y)) for x, y in a]
    leaf = (g6.box(1, *map(u, (0, 0, 1000, 400))) + g6.box(2, *map(u, (300, 100, 500, 300)))
            + g6.poly(1, p((0, 600), (1200, 600), (1200, 900), (400, 900), (400, 1400), (0, 1400)))
            + path(3, u(200), p((100, 200), (100, 1200), (900, 1200))))
    top = (place("LEAF", p((0, 0), (8 * 2000, 0), (0, 6 * 2500)), cols=8, rows=6)
           + place("LEAF", p((20000, 0)), 90) + place("LEAF", p((24000, 3000)), 180, True)
           + g6.box(1, *map(u, (-1000, 5000, 30000, 5200))) + g6.box(2, *map(u, (22000, 100, 22200, 300)))
           + path(1, u(400), p((0, 16000), (12000, 16000), (12000, 18000))))
    if off:
        top += g6.box(1, 1, -4000 * units // 1000, 1001 * units // 1000, -3000 * units // 1000)
    return library(units, [("LEAF", leaf), ("TOP", top)])


if __name__ == "__main__":
    for n in (1000, 2000, 4000, 10000):
        with open("u%d.gds" % n, "wb") as f:
            f.write(layout(n))
    with open("off4000.gds", "wb") as f:
        f.write(layout(4000, True))
    with open("x.dxf", "w") as f:                                # 2 mm x 1 mm, drawn in mm
        f.write("0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n4\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n0\nLWPOLYLINE\n8\nA\n90\n4\n70\n1\n"
                "10\n0\n20\n0\n10\n0.002\n20\n0\n10\n0.002\n20\n0.001\n10\n0\n20\n0.001\n0\nENDSEC\n0\nEOF\n")
