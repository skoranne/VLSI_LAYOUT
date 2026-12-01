#!/usr/bin/env python3
"""Semantic DEF / LEF comparison (independent of the C++ parser).

  defdiff.py A.def B.def        DEF: token streams equal after normalisation
  defdiff.py --lef A.lef B.lef  LEF: token streams equal

Normalisation (DEF):
  * comments dropped, whitespace ignored, '(' ')' ';' are tokens of their own;
  * '*' in a routing point "( x y [ext] )" is replaced by the previous point's value;
  * section counts ("NETS 50865 ;") are compared, too;
  * inside each "- ... ;" record of COMPONENTS / PINS / NETS / SPECIALNETS the "+" clauses that
    are not routing ("+ ROUTED|FIXED|COVER|NOSHIELD|SHIELD ... NEW ...") nor pin port content are
    compared as a multiset (clause order carries no meaning there).
Exit status 0 = equal; otherwise the first difference is printed.
"""
import gzip
import sys


def tokens(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as f:
        data = f.read()
    out, i, n = [], 0, len(data)
    while i < n:
        c = data[i]
        if c.isspace():
            i += 1
            continue
        if c == "#":
            while i < n and data[i] != "\n":
                i += 1
            continue
        if c in "();":
            out.append(c)
            i += 1
            continue
        if c == '"':
            j = i + 1
            while j < n:
                if data[j] == "\\":
                    j += 2
                    continue
                if data[j] == '"':
                    j += 1
                    break
                j += 1
            out.append(data[i:j])
            i = j
            continue
        j = i
        while j < n and not data[j].isspace() and data[j] not in "();":
            j += 1
        out.append(data[i:j])
        i = j
    return out


ROUTE = {"ROUTED", "FIXED", "COVER", "NOSHIELD", "SHIELD"}


def expand_stars(rec):
    """'*' in points -> previous value (routing points only: '( a b )' / '( a b c )')."""
    out = list(rec)
    px = py = None
    i = 0
    while i < len(out):
        if out[i] == "(" and i + 3 < len(out) and (out[i + 3] == ")" or (i + 4 < len(out) and out[i + 4] == ")")):
            a, b = out[i + 1], out[i + 2]
            if a == "*" and px is not None:
                out[i + 1] = px
            if b == "*" and py is not None:
                out[i + 2] = py
            px, py = out[i + 1], out[i + 2]
            i += 4
            continue
        i += 1
    return out


def canon_record(rec, sec):
    rec = expand_stars(rec) if sec in ("NETS", "SPECIALNETS") else rec
    # split into head (before first '+') and clauses
    clauses, cur, head = [], None, []
    for t in rec:
        if t == "+":
            if cur is not None:
                clauses.append(cur)
            cur = ["+"]
        elif cur is None:
            head.append(t)
        else:
            cur.append(t)
    if cur is not None:
        clauses.append(cur)
    if sec == "PINS":
        return head + [t for c in clauses for t in c]   # port structure is order dependent
    # routing clauses (with their continuation "+ SHAPE"/"+ STYLE"/"+ MASK"... parts) keep order
    fixed, free = [], []
    in_route = False
    for c in clauses:
        k = c[1] if len(c) > 1 else ""
        if k in ROUTE or (sec == "SPECIALNETS" and k in ("POLYGON", "RECT", "VIA")):
            in_route = True
            fixed.append(c)
        elif in_route and k in ("SHAPE", "STYLE", "MASK"):
            fixed.append(c)
        else:
            in_route = False
            free.append(c)
    return head + [t for c in fixed for t in c] + ["|"] + [t for c in sorted(free) for t in c]


def canon_def(toks):
    out, i, n = [], 0, len(toks)
    sec = None
    while i < n:
        t = toks[i]
        if t in ("COMPONENTS", "PINS", "NETS", "SPECIALNETS") and sec is None:
            sec = t
            out.append(t)
            i += 1
            continue
        if t == "END" and i + 1 < n and toks[i + 1] == sec:
            out += ["END", sec]
            sec = None
            i += 2
            continue
        if sec and t == "-":
            j = i
            while j < n and toks[j] != ";":
                j += 1
            out.append(("REC", tuple(canon_record(toks[i:j], sec))))
            i = j + 1
            continue
        out.append(t)
        i += 1
    return out


def show(x):
    return " ".join(x[1]) if isinstance(x, tuple) else x


def main():
    args = sys.argv[1:]
    lef = False
    if args and args[0] == "--lef":
        lef = True
        args = args[1:]
    if len(args) != 2:
        print(__doc__)
        return 2
    a, b = tokens(args[0]), tokens(args[1])
    if not lef:
        a, b = canon_def(a), canon_def(b)
    m = min(len(a), len(b))
    for k in range(m):
        if a[k] != b[k]:
            print("DIFF at item %d:" % k)
            print("  A: %s" % show(a[k])[:2000])
            print("  B: %s" % show(b[k])[:2000])
            return 1
    if len(a) != len(b):
        print("DIFF: length %d vs %d; first extra: %s" % (len(a), len(b), show((a if len(a) > len(b) else b)[m])[:500]))
        return 1
    print("EQUAL (%d %s)" % (len(a), "tokens" if lef else "items"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
