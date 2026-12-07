#!/usr/bin/env python3
"""Check src/DEPENDENCIES.txt against the Fortran `use` / `submodule` graph.

usage: check_deps.py [SRC_DIR] [--suggest]

For every object that DEPENDENCIES.txt knows (LIB_OBJS, mainmagparser.o and every object with a
rule line), each module it uses (or the parent of a submodule) must be built first: the object
that defines that module has to be reachable through the dependency lines. A missing edge lets
`make -j` race on the .mod file and, worse, an interface change does not recompile the users.

Exit status: number of missing edges (0 = consistent). --suggest prints rule lines to append.
"""
import glob
import os
import re
import sys


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    src = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    suggest = "--suggest" in sys.argv
    txt = open(os.path.join(src, "DEPENDENCIES.txt")).read().replace("\\\n", " ")
    m = re.search(r"^LIB_OBJS\s*=(.*)$", txt, re.M)
    libobjs = set(m.group(1).split()) if m else set()
    deps = {}
    for line in txt.splitlines():
        line = line.split("#", 1)[0]
        mm = re.match(r"^([\w\-]+\.o)\s*:(.*)$", line)
        if mm:
            deps.setdefault(mm.group(1), set()).update(mm.group(2).split())
    modfile, uses = {}, {}
    for f in sorted(glob.glob(os.path.join(src, "*.f90")) + glob.glob(os.path.join(src, "*.F90"))):
        o = os.path.basename(f).rsplit(".", 1)[0] + ".o"
        for line in open(f, errors="ignore"):
            s = line.split("!", 1)[0].strip().lower()
            a = re.match(r"^module\s+(\w+)\s*$", s)
            if a and a.group(1) != "procedure":
                modfile[a.group(1)] = o
            b = re.match(r"^use\s*(?:,\s*(\w+)\s*)?(?:::)?\s*(\w+)", s)
            if b and b.group(1) != "intrinsic":
                uses.setdefault(o, set()).add(b.group(2))
            c = re.match(r"^submodule\s*\(\s*(\w+)", s)
            if c:
                uses.setdefault(o, set()).add(c.group(1))

    def closure(o):
        seen, stack = set(), [o]
        while stack:
            for d in deps.get(stack.pop(), ()):
                if d not in seen:
                    seen.add(d)
                    stack.append(d)
        return seen

    missing = {}
    for o in sorted(libobjs | {"mainmagparser.o"} | set(deps)):
        if o not in uses:
            continue
        cl = closure(o)
        for u in sorted(uses[o]):
            mf = modfile.get(u)
            if mf and mf != o and mf not in cl:
                missing.setdefault(o, []).append((u, mf))
    n = sum(len(v) for v in missing.values())
    for o, lst in missing.items():
        for u, mf in lst:
            print("MISSING %s uses %s (%s)" % (o, u, mf))
    if suggest and missing:
        print("# --- lines to append to DEPENDENCIES.txt ---")
        for o, lst in missing.items():
            print("%s: %s" % (o, " ".join(sorted({mf for _, mf in lst}))))
    print("check_deps: %d missing edge(s) in %s" % (n, os.path.join(src, "DEPENDENCIES.txt")))
    return min(n, 125)


if __name__ == "__main__":
    sys.exit(main())
