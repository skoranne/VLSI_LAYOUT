#!/usr/bin/env python3
"""Generate router specs for the PIC regression (route_cases.spec) and the benchmark
(bench_N.spec: many bundles of many wires).  Lengths in dbu (1 nm)."""
import math, sys

def port(x, y, a, w): return f"{x:.6f} {y:.6f} {a} {w}"

def cases(path, bend="arc"):
    L = []
    L.append(f"opts layer 1 dt 0 bend {bend} radius 10000 euler_p 0.3 min_straight 1000 tol 0.25 pitch 3000")
    W = 500
    ox = 0
    # Z, S (small offset), straight, U, L (both turn senses), loop-around
    L.append(f"route manhattan {port(0,0,0,W)} {port(80000,40000,180,W)}")
    L.append(f"route manhattan {port(0,60000,0,W)} {port(80000,63000,180,W)}")
    L.append(f"route manhattan {port(0,90000,0,W)} {port(80000,90000,180,W)}")
    L.append(f"route manhattan {port(0,120000,0,W)} {port(10000,160000,0,W)}")
    L.append(f"route manhattan {port(120000,0,0,W)} {port(170000,50000,270,W)}")
    L.append(f"route manhattan {port(120000,100000,0,W)} {port(170000,60000,90,W)}")
    L.append(f"route manhattan {port(200000,0,0,W)} {port(205000,60000,180,W)}")
    # any angle: direct at 30 / 45 / 17.3 degrees, waypoints with arbitrary angles
    L.append(f"route direct {port(300000,0,30,W)} {port(380000,90000,225,W)}")
    L.append(f"route direct {port(300000,150000,45,W)} {port(400000,200000,180,W)}")
    L.append(f"route direct {port(450000,0,17.3,W)} {port(560000,40000,197.3,W)}")
    L.append(f"route waypoints {port(450000,100000,0,W)} {port(600000,210000,90,W)} wp 3 480000 100000 530000 140000 600000 150000")
    # tapered bundle-style route (straights widened to 1200 with 3 um tapers)
    L.append(f"route manhattan {port(0,300000,0,W)} {port(200000,380000,180,W)}")
    # electrical: per-segment widths, sharp corners (separate file section below)
    # bundles: Z (8 wires), L (6 wires), U (5 wires), rotated 30 degrees Z (6 wires)
    n = 8
    L.append(f"bundle {n}")
    for i in range(n):
        L.append(f"{port(700000, i*3000, 0, W)} {port(820000, 60000 + i*3000, 180, W)}")
    n = 6
    L.append(f"bundle {n}")
    for i in range(n):
        L.append(f"{port(900000, i*3000, 0, W)} {port(1000000 + i*3000, 90000, 270, W)}")
    n = 5
    L.append(f"bundle {n}")
    for i in range(n):
        L.append(f"{port(700000, 200000 + i*3000, 0, W)} {port(700000, 280000 + i*3000, 0, W)}")
    n = 6
    c, s = math.cos(math.radians(30)), math.sin(math.radians(30))
    L.append(f"bundle {n}")
    for i in range(n):
        ax, ay = 0, i*3000
        bx, by = 120000, 60000 + i*3000
        rx = lambda x, y: 1100000 + x*c - y*s
        ry = lambda x, y: 200000 + x*s + y*c
        L.append(f"{port(rx(ax,ay), ry(ax,ay), 30, W)} {port(rx(bx,by), ry(bx,by), 210, W)}")
    open(path, "w").write("\n".join(L) + "\n")

def tapered(path):
    L = ["opts layer 1 dt 0 bend arc radius 10000 min_straight 1000 tol 0.25 pitch 4000 taper_width 1200 taper_len 3000 min_wide_len 2000"]
    n = 8
    L.append(f"bundle {n}")
    for i in range(n):
        L.append(f"{port(0, i*4000, 0, 500)} {port(150000, 80000 + i*4000, 180, 500)}")
    L.append(f"route direct {port(0,-50000,20,500)} {port(200000,-20000,200,500)}")
    open(path, "w").write("\n".join(L) + "\n")

def electrical(path):
    L = ["opts layer 2 dt 0 bend sharp min_straight 2000 pitch 6000"]
    L.append(f"route manhattan {port(0,0,0,2000)} {port(60000,40000,180,2000)} widths 3 2000 4000 2000")
    L.append(f"route waypoints {port(0,80000,0,1500)} {port(90000,120000,180,1500)} wp 2 30000 80000 30000 120000 widths 3 1500 3000 1500")
    n = 10   # electrical bundle, ports already at pitch: no fanout stage
    L.append(f"bundle {n}")
    for i in range(n):
        L.append(f"{port(200000, i*6000, 0, 2000)} {port(300000, 100000 + i*6000, 180, 2000)}")
    open(path, "w").write("\n".join(L) + "\n")

def bench(path, nb, nw, bend="arc"):
    """nb bundles of nw wires each, tiled on a grid (Z bundles alternating up/down + L bundles)."""
    L = [f"opts layer 1 dt 0 bend {bend} radius 10000 euler_p 0.3 min_straight 1000 tol 0.25 pitch 3000"]
    side = int(math.ceil(math.sqrt(nb)))
    span = nw * 3000 + 100000
    for k in range(nb):
        gx, gy = (k % side) * (2*span + 100000), (k // side) * (2*span)
        L.append(f"bundle {nw}")
        if k % 2 == 0:
            for i in range(nw):
                L.append(f"{port(gx, gy + i*3000, 0, 500)} {port(gx + span, gy + span//2 + i*3000, 180, 500)}")
        else:
            for i in range(nw):
                L.append(f"{port(gx, gy + i*3000, 0, 500)} {port(gx + 50000 + i*3000, gy + span, 270, 500)}")
    open(path, "w").write("\n".join(L) + "\n")

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    cases(f"{out}/route_cases.spec")
    cases(f"{out}/route_euler.spec", bend="euler")
    tapered(f"{out}/route_tapered.spec")
    electrical(f"{out}/route_electrical.spec")
    bench(f"{out}/bench_small.spec", 16, 64)
    bench(f"{out}/bench_large.spec", 64, 128)
    bench(f"{out}/bench_euler.spec", 64, 128, bend="euler")
