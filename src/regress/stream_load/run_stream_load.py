#!/usr/bin/env python3
"""Streamed load of flat OASIS files (ldb_stream_batches): every route gives the same layers.

Flat files, one layer after the other or the layers mixed shape by shape, are loaded beside the
parser and on its thread, with and without compact layers, in parts, and by the full reader; the
layer areas are compared with a pixel count.  Layers the CTR does not use must be left out.

With `var anyangle 1` the layers with slanted shapes come from ldb_stream_shapes: contours in random order, a layer
of rectangles among them, are loaded by that route, by the full reader, in bands with the outlines sorted
first, and with the packed blocks on disk.  The trapezoids must be the same, and `exec oasout` must write the
same shapes.

Usage: run_stream_load.py [MAGPARSER.exe]     (default ../../MAGPARSER.exe)
"""
import math, os, random, re, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "../../MAGPARSER.exe").resolve())
LAYERS = [(1, 0), (2, 0), (3, 5), (4, 0)]                    # the last one is never used by the CTR
ROUTES = [("threaded", {}), ("one thread", {"OMP_NUM_THREADS": "1"}), ("no parser thread", {"LDB_STREAM_THREAD": "0"}),
          ("full reader", {"MAGPARSER_OASIS_STREAM": "0"}), ("not compact", {"MAGPARSER_COMPACT_LAYERS": "0"}),
          ("compact", {"MAGPARSER_COMPACT_LAYERS": "1"}), ("parts", {"MAGPARSER_COMPACT_LAYERS": "1", "MAGPARSER_STREAM_PART_BOXES": "1003"})]


def uint(v):
    o = b""
    while True:
        o += bytes([v & 127 | (128 if v > 127 else 0)]); v >>= 7
        if not v: return o


def sint(v): return uint(v << 1 if v >= 0 else -v << 1 | 1)
def text(s): return uint(len(s)) + s.encode()


def oasis(shapes):
    o = [b"%SEMI-OASIS\r\n" + b"\x01" + text("1.0") + uint(0) + uint(1000) + uint(0) + uint(0) * 12, uint(14) + text("TOP")]
    for (l, d), x, y, w, h, n, p in shapes:                   # n in a row, pitch p
        o.append(uint(20) + bytes([0b01111011 | (4 if n > 1 else 0)]) + uint(l) + uint(d) + uint(w) + uint(h) + sint(x) + sint(y) + (uint(2) + uint(n - 2) + uint(p) if n > 1 else b""))
    return b"".join(o) + b"\x02" + uint(256 - 3 - 1) + b"\0" * 253


def shapes(r, n, mixed):
    s = [(r.choice(LAYERS), r.randrange(-2000, 2000), r.randrange(-2000, 2000), r.randrange(0, 30), r.randrange(1, 30), r.choice([1, 1, 1, 7]), r.randrange(5, 60)) for _ in range(n)]
    return s if mixed else sorted(s, key=lambda t: t[0])



AA_ROUTES = [("full reader", {"MAGPARSER_OASIS_STREAM": "0"}), ("streamed", {}), ("one thread", {"OMP_NUM_THREADS": "1"}),
             ("bands", {"MAGPARSER_AA_BAND_EDGES": "3000"}), ("on disk", {"MAGPARSER_AA_BAND_EDGES": "3000", "MAGPARSER_COLD_RAM_GB": "0"}),
             ("on disk, one pass", {"MAGPARSER_AA_BAND_EDGES": "0", "MAGPARSER_COLD_RAM_GB": "0"}),
             ("coders in memory", {"MAGPARSER_AA_BAND_EDGES": "5000", "MAGPARSER_COLD_CODER": "1"})]


def contours(r, n):
    o = [b"%SEMI-OASIS\r\n" + b"\x01" + text("1.0") + uint(0) + uint(1000) + uint(0) + uint(0) * 12, uint(14) + text("TOP")]
    for _ in range(n):
        x, y = r.randrange(-40000, 40000), r.randrange(-40000, 40000); k = r.randrange(8)
        if k == 0:                                             # layer 2: rectangles only
            o.append(uint(20) + b"\x7b" + uint(2) + uint(0) + uint(r.randrange(1, 900)) + uint(r.randrange(1, 900)) + sint(x) + sint(y)); continue
        m, a, q = r.randrange(3, 90), r.randrange(20, 900), r.random() / 3
        v = [(x + round(a * (1 + q * math.cos(3 * t)) * math.cos(t)), y + round(a * (1 + q * math.cos(3 * t)) * math.sin(t))) for t in (2 * math.pi * i / m for i in range(m))]
        g = b"".join(uint(abs(c[0] - b[0]) << 2 | (2 if c[0] < b[0] else 0) | 1) + sint(c[1] - b[1]) for b, c in zip(v, v[1:]))
        o.append(uint(21) + b"\x3b" + uint(3 if k == 1 else 1) + uint(5 if k == 1 else 0) + uint(4) + uint(m - 1) + g + sint(v[0][0]) + sint(v[0][1]))
    return b"".join(o) + b"\x02" + uint(256 - 3 - 1) + b"\0" * 253


def anyangle(t):
    """Runs and failures of the any-angle routes."""
    fails = runs = 0; oas = t / "a.oas"; ctr = t / "a.ctr"; oas.write_bytes(contours(random.Random(5), 6000))
    ctr.write_text(f"program p\nvar temp_folder {t}/\nvar anyangle 1\nvar abort_on_assert_zero 2\ndecl design d = {oas}\ndecl memory m = nothing\n"
                   "exec run m:u = d:L1_D0 + d:L3_D5\nexec run m:n = d:L1_D0 @ d:L2_D0\nexec run m:b = d:L2_D0 + d:L2_D0\nexec run m:g = d:L1_D0 GROW nothing 0.01\n"
                   f"exec oasout d:L1_D0 {t}/o.oas 1 0\ndecl design e = {t}/o.oas\nexec run m:x = d:L1_D0 ^ e:L1_D0\nexec run m:nothing = m:x ASSERT_ZERO m:nothing\nend\n")
    first = None
    for route, env in AA_ROUTES:
        e = dict(os.environ, MAGPARSER_LAYER_DIGEST="1", OMP_NUM_THREADS="4"); e.update(env); runs += 1; bad = []
        p = subprocess.run([EXE, str(ctr), "64", "--flat"], cwd=str(t), env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, timeout=300)
        dg = re.findall(r"LAYER_DIGEST line=\d+ (layer=.*)", p.stdout); first = first or dg
        if p.returncode or len(dg) < 5 or "ERROR" in p.stdout: bad.append(f"rc {p.returncode}, {len(dg)} digests")
        if dg != first: bad.append("other results than by the full reader")
        if ("shapes streamed" in p.stdout) != (route != "full reader"): bad.append("the wrong route")
        if "bands" in route and "sorted by rows" not in p.stdout: bad.append("the outlines were not sorted")
        if bad: fails += 1; print(f"[FAIL] any-angle, {route}: " + "; ".join(bad) + "\n" + p.stdout[-600:])
    return runs, fails


def area(sh, layer):
    rows = {}
    for l, x, y, w, h, n, p in sh:
        if l != layer or not w: continue
        for k in range(n):
            for j in range(y, y + h): rows.setdefault(j, []).append((x + k * p, x + k * p + w))
    t = 0
    for v in rows.values():
        v.sort(); end = -10**9
        for a, b in v: t += max(0, b - max(a, end)); end = max(end, b)
    return t


def main():
    fails = runs = 0
    with tempfile.TemporaryDirectory(prefix="stream_load_") as t:
        t = Path(t)
        for name, n, mixed in (("small", 40, False), ("sorted", 30000, False), ("mixed", 30000, True), ("few switches", 3000, True)):
            sh = shapes(random.Random(n + mixed), n, mixed); oas = t / "d.oas"; oas.write_bytes(oasis(sh)); want = [area(sh, l) for l in LAYERS[:3]]
            ctr = t / "d.ctr"
            ctr.write_text(f"program p\nvar temp_folder {t}/\ndecl design d = {oas}\ndecl memory m = nothing\n" +
                           "".join(f"exec run m:r{i} = d:L{l}_D{d} + d:L{l}_D{d}\n" for i, (l, d) in enumerate(LAYERS[:3])) + "end\n")
            first = None
            for route, env in ROUTES:
                e = dict(os.environ, MAGPARSER_LAYER_DIGEST="1", OMP_NUM_THREADS="4"); e.update(env); runs += 1
                p = subprocess.run([EXE, str(ctr), "64", "--flat"], cwd=str(t), env=e, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, timeout=120)
                dg = re.findall(r"LAYER_DIGEST line=\d+ layer=m:\S*r(\d+) n=(\d+) area=(\d+) hsum=(\S+) hxor=(\S+)", p.stdout)
                streamed = "Streamed OASIS" in p.stdout; bad = []
                if p.returncode or [int(d[2]) for d in dg] != want: bad.append(f"rc {p.returncode}, areas {[d[2] for d in dg]}, should be {want}")
                if streamed != (route != "full reader"): bad.append("streamed" if streamed else "not streamed")
                if streamed and ("L4_D0" in p.stdout or "skipped 1 unused" not in p.stdout): bad.append("an unused layer was loaded")
                first = first or dg
                # the cut of a union into boxes may follow the order of its operand, so not for every route
                if "thread" in route and dg != first: bad.append("other boxes than by the first route")
                if bad: fails += 1; print(f"[FAIL] {name}, {route}: " + "; ".join(bad))
        # a coordinate beyond 32 bits stops the load on every route
        oas.write_bytes(oasis([(LAYERS[0], 0, 0, 5, 5, 1, 1), (LAYERS[0], 2**31, 0, 5, 5, 1, 1)]))
        for route, env in ROUTES[:4]:
            e = dict(os.environ, OMP_NUM_THREADS="4"); e.update(env); runs += 1
            p = subprocess.run([EXE, str(ctr), "64", "--flat"], cwd=str(t), env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, timeout=120)
            if not p.returncode or "32-bit coordinate range" not in p.stdout: fails += 1; print(f"[FAIL] wide coordinate, {route}: rc {p.returncode}")
        r, f = anyangle(t); runs += r; fails += f
    print(f"{'FAIL' if fails else 'PASS'} stream_load: {runs} runs, {fails} failures")
    return bool(fails)


sys.exit(main())
