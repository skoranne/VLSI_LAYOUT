#!/usr/bin/env python3
"""Crafted hostile OASIS/GDSII inputs for the layout DB readers (regressions/fuzz/run_fuzz.sh).

usage: mk_bombs.py OUTDIR

Every file must be rejected (or handled) cleanly: an error message, no crash, bounded time and
memory. Each file name is listed in BOMBS with the outcome run_fuzz.sh expects.
"""
import os
import struct
import sys


def u(v):
    o = bytearray()
    while True:
        b = v & 0x7f
        v >>= 7
        if v:
            o.append(b | 0x80)
        else:
            o.append(b)
            return bytes(o)


def s(x):
    return u(len(x)) + x


MAG = b"%SEMI-OASIS\r\n"
START = b"\x01" + s(b"1.0") + u(0) + u(1000) + u(1)      # unit 1000/um, table offsets at END
END = b"\x02" + b"\x00" * 254 + u(0)


def cell(n):
    return b"\x0e" + s(n)


def rect(extra=b""):
    # info 0x7b: S=0 W H X Y L D, no repetition
    return b"\x14" + bytes([0x7b]) + u(1) + u(0) + u(10) + u(10) + u(0) + u(0) + extra


def place(name):
    return b"\x11" + bytes([0xb0]) + s(name) + u(0) + u(0)


# name -> (bytes builder, expected: "error" = must fail with a message, "ok" = may load,
#          "error_or_cap" = error or callback cap)
def build():
    B = {}
    # 1. repetition bomb: RECTANGLE with a 2^20 x 2^20 lattice (1.1e12 boxes, 300 bytes)
    r = (b"\x14" + bytes([0x40 | 0x20 | 0x10 | 0x08 | 0x04 | 0x01 | 0x02]) + u(1) + u(0) + u(10) + u(10)
         + u(0) + u(0) + u(1) + u(2 ** 20) + u(2 ** 20) + u(20) + u(20))
    B["bomb_rect.oas"] = (MAG + START + cell(b"TOP") + r + END, "error")
    # 2. repetition dimension beyond 2^31
    r = (b"\x14" + bytes([0x7f]) + u(1) + u(0) + u(10) + u(10) + u(0) + u(0) + u(2) + u(2 ** 40) + u(20))
    B["bomb_dim.oas"] = (MAG + START + cell(b"TOP") + r + END, "error")
    # 3. CBLOCK claiming 2^42 uncompressed bytes for 4 compressed ones
    B["cblock_big.oas"] = (MAG + START + cell(b"TOP") + b"\x22" + u(0) + u(2 ** 42) + u(4) + b"\x03\x00\x00\x00" + END, "error")
    # 4. deep hierarchy: a chain of 5000 cells (the walk depth cap is 1000)
    body = b""
    N = 5000
    for i in range(N):
        body += cell(b"C%d" % i) + place(b"C%d" % (i + 1))
    body += cell(b"C%d" % N) + rect()
    B["deep.oas"] = (MAG + START + body + END, "error_or_load")
    # 5. cycle A -> B -> A
    B["cycle.oas"] = (MAG + START + cell(b"A") + place(b"B") + cell(b"B") + place(b"A") + rect() + END, "ok")
    # 6. irregular repetition whose offsets overflow int64 (grid 2^62)
    r = b"\x14" + bytes([0x7f]) + u(1) + u(0) + u(10) + u(10) + u(0) + u(0) + u(5) + u(1) + u(2 ** 62) + u(3) + u(3) + u(3)
    B["ovf.oas"] = (MAG + START + cell(b"TOP") + r + END, "error")
    # 7. layer number beyond int
    r = b"\x14" + bytes([0x7b]) + u(2 ** 40) + u(0) + u(10) + u(10) + u(0) + u(0)
    B["layer_big.oas"] = (MAG + START + cell(b"TOP") + r + END, "error")
    # 8. point-list count far beyond the record
    p = b"\x15" + bytes([0x3b]) + u(1) + u(0) + u(4) + u(2 ** 40) + u(0) + u(0)
    B["ptlist_count.oas"] = (MAG + START + cell(b"TOP") + p + END, "error")
    # 9. the same cell defined twice (OASIS)
    B["dup_cell.oas"] = (MAG + START + cell(b"X") + rect() + cell(b"X") + rect() + END, "error")
    # 10. the same structure defined twice (GDSII)
    B["dup_cell.gds"] = (gds_dup(), "error")
    # 11. DAG explosion: 40 levels, each placing the next twice (2^40 flat shapes)
    body = b""
    for i in range(40):
        body += cell(b"D%d" % i) + place(b"D%d" % (i + 1)) * 2
    body += cell(b"D40") + rect()
    B["dag.oas"] = (MAG + START + body + END, "error_or_cap")
    return B


def gds_rec(rt, dt, data=b""):
    n = 4 + len(data)
    return struct.pack(">HBB", n, rt, dt) + data


def gds_dup():
    out = gds_rec(0x00, 0x02, struct.pack(">h", 600))
    out += gds_rec(0x01, 0x02, b"\x00" * 24)
    out += gds_rec(0x02, 0x06, b"LIB\x00")
    # UNITS 1e-3, 1e-9 (GDSII reals)
    out += gds_rec(0x03, 0x05, bytes.fromhex("3E4189374BC6A7EF") + bytes.fromhex("3944B82FA09B5A54"))
    for _ in range(2):
        out += gds_rec(0x05, 0x02, b"\x00" * 24)
        out += gds_rec(0x06, 0x06, b"X\x00")
        out += gds_rec(0x08, 0x00)                                   # BOUNDARY
        out += gds_rec(0x0D, 0x02, struct.pack(">h", 1))
        out += gds_rec(0x0E, 0x02, struct.pack(">h", 0))
        pts = [(0, 0), (10, 0), (10, 10), (0, 10), (0, 0)]
        out += gds_rec(0x10, 0x03, b"".join(struct.pack(">ii", x, y) for x, y in pts))
        out += gds_rec(0x11, 0x00)
        out += gds_rec(0x07, 0x00)
    out += gds_rec(0x04, 0x00)
    return out


def main():
    d = sys.argv[1]
    os.makedirs(d, exist_ok=True)
    for name, (data, exp) in build().items():
        with open(os.path.join(d, name), "wb") as fh:
            fh.write(data)
        print(name, exp)


if __name__ == "__main__":
    main()
