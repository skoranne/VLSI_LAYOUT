#!/usr/bin/env python3
"""Inputs of the w7 regressions, written record by record (no layout tool needed)."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "w6"))
import gen_inputs as g6


def library(units, cells):
    """GDSII file with `units` database units per micron."""
    out = (g6.rec(0, 2, g6.struct.pack(">h", 600)) + g6.rec(1, 2, b"\0\1" * 12) + g6.rec(2, 6, g6.text("W7"))
           + g6.rec(3, 5, g6.real8(1.0 / units) + g6.real8(1e-6 / units)))
    for name, body in cells:
        out += g6.rec(5, 2, b"\0\1" * 12) + g6.rec(6, 6, g6.text(name)) + body + g6.rec(7, 0)
    return out + g6.rec(4, 0)


def write(name, data):
    with open(name, "wb") as f:
        f.write(data)


for u in (1000, 2000):                      # one box of 1 um x 1 um and one 3 um away
    write("u%d.gds" % u, library(u, [("TOP", g6.box(1, 0, 0, u, u) + g6.box(1, 4 * u, 0, 5 * u, u)
                                       + g6.box(2, 0, 0, u, u))]))
write("ubad.gds", library(1500.5, [("TOP", g6.box(1, 0, 0, 100, 100))]))
write("trunc.gds", library(1000, [("TOP", g6.box(1, 0, 0, 100, 100))])[:-60])

# layers written alternately, 400 times: the streaming loader must not make a part per switch
body = b"".join(g6.box(1, 20 * i, 0, 20 * i + 10, 10) + g6.box(2, 20 * i, 50, 20 * i + 10, 60) for i in range(400))
write("alt.gds", library(1000, [("TOP", body)]))
