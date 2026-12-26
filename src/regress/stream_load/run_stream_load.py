#!/usr/bin/env python3
"""Streamed load of flat OASIS files (ldb_stream_batches): every route gives the same layers.

Flat files, one layer after the other or the layers mixed shape by shape, are loaded beside the
parser and on its thread, with and without compact layers, in parts, and by the full reader; the
layer areas are compared with a pixel count.  Layers the CTR does not use must be left out.

Usage: run_stream_load.py [MAGPARSER.exe]     (default ../../MAGPARSER.exe)
"""
import os, random, re, subprocess, sys, tempfile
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
    print(f"{'FAIL' if fails else 'PASS'} stream_load: {runs} runs, {fails} failures")
    return bool(fails)


sys.exit(main())
