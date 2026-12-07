#!/usr/bin/env python3
"""Write a small deterministic .mag with overlapping random rectangles on two layers
(poly, metal1) for the W2 banded-vs-unbanded regression.  usage: gen_mag.py OUT.mag [N]"""
import random
import sys

out = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 600
rng = random.Random(20261207)
with open(out, "w") as f:
    f.write("magic\ntech sky130A\ntimestamp 0\n")
    for layer in ("poly", "metal1"):
        f.write(f"<< {layer} >>\n")
        for _ in range(n):
            x = rng.randrange(0, 4000, 5)
            y = rng.randrange(0, 4000, 5)
            w = rng.randrange(5, 200, 5)
            h = rng.randrange(5, 200, 5)
            f.write(f"rect {x} {y} {x + w} {y + h}\n")
    f.write("<< end >>\n")
