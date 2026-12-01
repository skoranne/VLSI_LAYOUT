#!/usr/bin/env python3
"""Make the netxcheck regression input: data/bubblesort.def.gz with one open and one short.

  make_netx_mutant.py in.def[.gz] out.def

  open : net CLK loses the via "NEW met1 ( 1610 84830 ) M1M2_PR", which joins its met1 wire from the
         pin CLK to its met2 wire (expected: OPEN CLK, GAP met1 -> met2 at (1.61, 84.83) um)
  short: net EN_get gets a copy of CLK's wire "met2 ( 1610 82790 ) ( * 84830 )"
         (expected: SHORT CLK <-> EN_get, DIRECT, on met2 from (1.61, 82.79) to (1.61, 84.83) um)
"""
import gzip
import sys


def main():
    src, dst = sys.argv[1], sys.argv[2]
    op = gzip.open if src.endswith(".gz") else open
    with op(src, "rt") as f:
        lines = f.read().split("\n")
    out, net, did_open, did_short = [], None, False, False
    for ln in lines:
        t = ln.split()
        if len(t) >= 2 and t[0] == "-":
            net = t[1]
        if net == "CLK" and not did_open and ln.strip() == "NEW met1 ( 1610 84830 ) M1M2_PR":
            did_open = True
            continue
        out.append(ln)
        if net == "EN_get" and not did_short and ln.strip().startswith("+ ROUTED"):
            out.append("      NEW met2 ( 1610 82790 ) ( * 84830 )")
            did_short = True
    if not (did_open and did_short):
        sys.exit("make_netx_mutant: the expected CLK / EN_get routing was not found")
    with open(dst, "w") as f:
        f.write("\n".join(out))


if __name__ == "__main__":
    main()
