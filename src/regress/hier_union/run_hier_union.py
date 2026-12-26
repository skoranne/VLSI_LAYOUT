#!/usr/bin/env python3
"""Booleans of loaded layers: hierarchical mode and --flat against a pixel count.

The cells of a hierarchical answer may overlap (a union: the boxes of A and those of B).  The layer
MAGPARSER gets must hold every place once: A + A had twice the area of A.  Also with a new parse for the operations (HIERBOOL_KEEP_MB=0) and
with one thread: the same boxes.

Usage: run_hier_union.py [MAGPARSER.exe]     (default ../../MAGPARSER.exe)
"""
import os, random, re, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "../../MAGPARSER.exe").resolve())
LAYERS = [(1, 0), (2, 0), (3, 0)]


def uint(v):
    o = b""
    while True:
        o += bytes([v & 127 | (128 if v > 127 else 0)]); v >>= 7
        if not v: return o


def sint(v): return uint(v << 1 if v >= 0 else -v << 1 | 1)
def text(s): return uint(len(s)) + s.encode()


def oasis(cells):
    """cells: [(name, [(layer, x, y, w, h)], [(child, x, y, nx, ny, px, py)])], children first"""
    o = b"%SEMI-OASIS\r\n" + b"\x01" + text("1.0") + uint(0) + uint(1000) + uint(0) + uint(0) * 12
    for name, boxes, places in cells:
        o += uint(14) + text(name)
        for (l, d), x, y, w, h in boxes:
            o += uint(20) + bytes([0b01111011]) + uint(l) + uint(d) + uint(w) + uint(h) + sint(x) + sint(y)
        for child, x, y, nx, ny, px, py in places:
            rep = nx > 1 or ny > 1                            # repetition type 1 needs both counts >= 2
            o += uint(17) + bytes([0b10110000 | (8 if rep else 0)]) + text(child) + sint(x) + sint(y)
            if rep: o += uint(1) + uint(nx - 2) + uint(ny - 2) + uint(px) + uint(py)
    o += b"\x02"
    return o + uint(256 - 3 - 1) + b"\0" * (256 - 3 - 1) + b"\0"      # END: 256 bytes, no validation


def design(seed):
    r = random.Random(seed)
    def boxes(n, s): return [(r.choice(LAYERS), r.randrange(s), r.randrange(s), r.randrange(1, 9), r.randrange(1, 9)) for _ in range(n)]
    leaf = ("LEAF", boxes(12, 20), [])
    mid = ("MID", boxes(10, 60), [("LEAF", r.randrange(20), r.randrange(20), 3, 2, r.randrange(12, 30), r.randrange(12, 30)), ("LEAF", 5, 5, 1, 1, 0, 0)])
    top = ("TOP", boxes(15, 200), [("MID", r.randrange(30), r.randrange(30), 2, 3, r.randrange(50, 90), r.randrange(50, 90)), ("LEAF", 100, 7, 1, 1, 0, 0)])
    return [leaf, mid, top]


def pixels(cells):
    by = {c[0]: c for c in cells}; px = {l: set() for l in LAYERS}
    def walk(name, dx, dy):
        _, bx, pl = by[name]
        for l, x, y, w, h in bx: px[l].update((dx + x + i, dy + y + j) for i in range(w) for j in range(h))
        for c, x, y, nx, ny, sx, sy in pl:
            for i in range(nx):
                for j in range(ny): walk(c, dx + x + i * sx, dy + y + j * sy)
    walk("TOP", 0, 0)
    return px


def main():
    fails = checks = nonempty = 0
    with tempfile.TemporaryDirectory(prefix="hier_union_") as t:
        t = Path(t)
        for seed in range(6):
            cells = design(seed); px = pixels(cells); oas = t / f"d{seed}.oas"; oas.write_bytes(oasis(cells))
            ops, want = [], []
            for a in LAYERS:
                for b in LAYERS:
                    for op, f in (("+", set.union), ("*", set.intersection), ("NOT", set.difference), ("^", set.symmetric_difference)):
                        ops.append(f"exec run m:r{len(ops)} = d:L{a[0]}_D{a[1]} {op} d:L{b[0]}_D{b[1]}"); want.append(len(f(px[a], px[b])))
            ctr = t / f"d{seed}.ctr"
            ctr.write_text(f"program p\nvar temp_folder {t}/\ndecl hierdesign d = {oas}\ndecl memory m = nothing\n" + "\n".join(ops) + "\nend\n")
            first = None
            for what, env, args in (("hierarchical", {}, []), ("parsed again", {"HIERBOOL_KEEP_MB": "0"}, []), ("one thread", {"OMP_NUM_THREADS": "1"}, []), ("flat", {}, ["--flat"])):
                e = dict(os.environ, MAGPARSER_LAYER_DIGEST="1", OMP_NUM_THREADS="4"); e.update(env)
                p = subprocess.run([EXE, str(ctr), "64"] + args, cwd=t, env=e, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, timeout=120)
                dg = re.findall(r"LAYER_DIGEST line=\d+ layer=m:\S*r(\d+) n=(\d+) area=(\d+) hsum=(\S+) hxor=(\S+)", p.stdout)
                area = [int(d[2]) for d in dg]; checks += len(want); nonempty += sum(v > 0 for v in want)
                if p.returncode or area != want:
                    bad = [(o[9:], g, w) for o, g, w in zip(ops, area, want) if g != w]
                    fails += max(1, len(bad)); print(f"[FAIL] design {seed} {what}: rc {p.returncode}, {len(area)} results, area is / should be: {bad[:4]}")
                if what == "hierarchical":
                    first = dg
                    if "hierarchical boolean applied: op=+" not in p.stdout: fails += 1; print(f"[FAIL] design {seed}: the hierarchical route was not taken")
                elif what != "flat" and dg != first: fails += 1; print(f"[FAIL] design {seed} {what}: other boxes than in the first run")
    print(f"{'FAIL' if fails else 'PASS'} hier_union: {checks} areas, {nonempty} not empty, {fails} failures")
    return bool(fails or nonempty < checks // 2)


sys.exit(main())
