#!/usr/bin/env python3
"""write OUT.oas: 400 placements of a cell with 20 pairs of overlapping boxes on 1/0 and 2/0.
cells IN.oas: "kept cells" when the file has more than one cell (the hierarchy of the operation),
else "no kept cells".  CBLOCKs are inflated; records are not parsed, cell names are searched for."""
import sys
import zlib


def uint(v):
    o = b""
    while True:
        o += bytes([v & 127 | (128 if v > 127 else 0)]); v >>= 7
        if not v: return o


def text(s): return uint(len(s)) + s.encode()


def write(path):
    o = b"%SEMI-OASIS\r\n" + b"\x01" + text("1.0") + uint(0) + uint(1000) + uint(0) + uint(0) * 12
    o += uint(14) + text("LEAF")
    for i in range(20):
        for layer, dx in ((1, 0), (2, 20)):
            o += uint(20) + bytes([0b01111011]) + uint(layer) + uint(0) + uint(60) + uint(60) + uint(2 * (100 * i + dx)) + uint(0)
    o += uint(14) + text("TOP") + uint(17) + bytes([0b10111000]) + text("LEAF") + uint(0) + uint(0)
    o += uint(1) + uint(18) + uint(18) + uint(2500) + uint(200)
    o += b"\x02" + uint(252) + b"\0" * 252 + b"\0"
    open(path, "wb").write(o)


def cells(path):
    d = open(path, "rb").read()
    assert d.startswith(b"%SEMI-OASIS\r\n"), "not OASIS"
    data = d
    for i in range(13, len(d)):             # a CBLOCK: 34, type 0, two lengths, deflate data
        if d[i] == 34 and d[i + 1:i + 2] == b"\0":
            j = i + 2
            for _ in range(2):
                while j < len(d) and d[j] > 127: j += 1
                j += 1
            try: data += zlib.decompressobj(-15).decompress(d[j:])
            except zlib.error: pass
    print("kept cells" if b"LEAF" in data else "no kept cells")


{"write": write, "cells": cells}[sys.argv[1]](sys.argv[2])
