#!/usr/bin/env python3
"""Build the small in-repo SKY130 library for the def2oas_rt regression (data/sky130_mini).

  make_mini_lib.py PDK_DIR OUT_DIR A.def[.gz] [B.def ...]

PDK_DIR holds sky130_fd_sc_hd__nom.tlef, sky130_ef_sc_hd.lef, sky130_fd_sc_hd.lef and
sky130_fd_sc_hd.gds (the IIC-OSIC-TOOLS 2026.08 copies). The tech LEF and the ef LEF are copied whole;
the fd LEF keeps every statement except the MACROs no DEF uses; the GDS keeps the used cells and
the cells they call (cut with KLayout: KLAYOUT_HOME/klayout, needs LD_LIBRARY_PATH as for the XOR).
"""
import gzip
import os
import re
import shutil
import subprocess
import sys


def used_macros(defs):
    used = set()
    for d in defs:
        op = gzip.open if d.endswith(".gz") else open
        with op(d, "rt") as f:
            insec = False
            for line in f:
                t = line.split()
                if not t:
                    continue
                if t[0] == "COMPONENTS":
                    insec = True
                elif t[0] == "END" and len(t) > 1 and t[1] == "COMPONENTS":
                    insec = False
                elif insec and t[0] == "-" and len(t) > 2:
                    used.add(t[2])
    return used


def trim_lef(src, dst, keep):
    out, skip, name = [], False, None
    with open(src) as f:
        for line in f:
            m = re.match(r"\s*MACRO\s+(\S+)", line)
            if m and not skip:
                name = m.group(1)
                skip = name not in keep
            if not skip:
                out.append(line)
            if name and re.match(r"\s*END\s+%s\s*$" % re.escape(name), line):
                skip, name = False, None
    with open(dst, "w") as f:
        f.writelines(out)


KL_CUT = r'''
import pya
g = globals()
keep = set(g["cells"].split(","))
ly = pya.Layout(); ly.read(g["src"])
want = set()
for c in ly.each_cell():
    if c.name in keep:
        want.add(c.cell_index()); want |= set(c.called_cells())
ly.delete_cells([c.cell_index() for c in ly.each_cell() if c.cell_index() not in want])
ly.write(g["dst"])
print("kept %d cells" % ly.cells())
'''


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        return 2
    pdk, out, defs = sys.argv[1], sys.argv[2], sys.argv[3:]
    os.makedirs(out, exist_ok=True)
    keep = used_macros(defs)
    for f in ("sky130_fd_sc_hd__nom.tlef", "sky130_ef_sc_hd.lef"):
        shutil.copy(os.path.join(pdk, f), os.path.join(out, f))
    trim_lef(os.path.join(pdk, "sky130_fd_sc_hd.lef"), os.path.join(out, "sky130_fd_sc_hd.lef"), keep)
    kl = os.path.join(os.environ.get("KLAYOUT_HOME", "/scratch1/skoranne/OSS_EDA_TOOLS/klayout-0.30.3/bin-release"), "klayout")
    script = os.path.join(out, ".cut.py")
    with open(script, "w") as f:
        f.write(KL_CUT)
    subprocess.run([kl, "-b", "-r", script, "-rd", "src=" + os.path.join(pdk, "sky130_fd_sc_hd.gds"),
                    "-rd", "dst=" + os.path.join(out, "sky130_fd_sc_hd.gds"), "-rd", "cells=" + ",".join(sorted(keep))],
                   check=True)
    os.remove(script)
    print("%d macros -> %s" % (len(keep), out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
