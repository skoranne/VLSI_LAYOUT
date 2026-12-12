#!/usr/bin/env python3
"""Audit OpenMP hot paths for the ifx polymorphism / allocatable-copy hazard (see ../AGENTS.md).

usage: hotpath_audit.py [SRC_DIR] [--all] [--min-score N] [--tsv] [--strict] [FILE.f90 ...]

On Intel Xeon, ifx turns these constructs inside an OpenMP region into per-call writes of global
RTTI/descriptor data (cache-line ping-pong between threads) or per-iteration heap traffic:

  CLASS   call of a procedure with a class(...) dummy argument
  TBP     call of a type-bound procedure (x%proc(...)) or type-bound operator (box1 == box2), even
          on a concrete type
  ACOPY   intrinsic assignment of a derived type that has allocatable components
  AFUNC   reference to a function whose result is a derived type with allocatable components
  ARES    reference to a function with an allocatable (array or deferred-length string) result
  ALLOC   allocate / deallocate / move_alloc inside the region body
  GETENV  get_environment_variable inside the region body
  FSHARE  per-iteration write to a per-thread slot of a shared array (x(tid) = .., x(tid)%n = ..,
          call push(x(tid), ..)): adjacent slots share cache lines (false sharing)

Every `!$omp parallel`, `!$omp do`, `!$omp loop`, `!$omp taskloop`, `!$omp target` (compute) region of
the scanned files is examined.  Only the lexical region body is scanned (callees are not followed).
A line ending with `! hotpath-ok` (or a region directive followed by such a comment) is exempt:
use it for an allocation that runs once per thread/chunk rather than per iteration.

Each finding gets a hotness score from the file / enclosing routine (Booleans, PNum, merge, FASCL,
topological selects, trapezoid sweeps, compact encode are hot; tests, viewer, I/O are cold).
Exit status: 0, unless --strict, then the number of findings with score >= --min-score (default 5).
"""
import glob
import os
import re
import sys

HOT_FILES = [  # (regex on basename, score, area)
    (r"^design_boolean_impl", 10, "Boolean"),
    (r"^(pnummerge|pnum_cc|gpu_pnummerge)", 9, "PNum"),
    (r"^(boxmerge|RLEMerge|rtree|boolean_ops_rtree)", 8, "merge"),
    (r"^(fascl|property_table|measure)", 8, "FASCL"),
    (r"^(design_topo_impl|interaction|trap_topo)", 8, "topo"),
    (r"^trap_", 7, "trap"),
    (r"^(design_impl|design_device_impl|band_exec|anyangle_ops|boost_polygon)", 7, "engine"),
    (r"^(compact_layer|compressed_spatial_index|box_codec|box_compression|compact_)", 6, "compact"),
    (r"^(test_|bench_|viewer_|magviewer|shape_processor|compute_using)", 0, "test/viewer"),
]
HOT_ROUTINE = re.compile(r"calculate|pnumloop|merge|sweep|stitch|encode|interact|select|boolean|fascl|connect", re.I)

KEYWORDS = set("""if then else elseif endif do enddo end call allocate deallocate select case where
 forall while return exit cycle size lbound ubound present allocated associated real int dble min max
 abs mod merge any all count sum maxval minval huge tiny nint floor ceiling sqrt iand ior ieor ishft
 btest ibset ibclr shape reshape pack transfer len trim adjustl index achar iachar char ichar not and
 or kind sign maxloc minloc spread lge lgt lle llt null c_loc c_f_pointer int8 int16 int32 int64
 real32 real64 omp_get_thread_num omp_get_num_threads move_alloc storage_size cshift eoshift popcnt
 leadz trailz dot_product matmul exp log atan2 cos sin hypot modulo dim product""".split())


def logical_lines(path):
    """Yield (lineno, code_lower, raw_comment) with continuations joined and comments stripped.
    OpenMP directives are returned as code beginning with '!$omp'."""
    try:
        raw = open(path, errors="ignore").read().splitlines()
    except OSError:
        return
    buf, start, ok = "", None, False
    for i, line in enumerate(raw, 1):
        s = line.strip()
        low = s.lower()
        if low.startswith("!$omp") or low.startswith("!$acc"):
            body = s[5:].strip()
            cont = body.endswith("&")
            body = body.rstrip("&").strip()
            if buf and start is not None and buf.startswith("!$"):
                buf += " " + body.lstrip("&")
            else:
                buf, start = s[:5].lower() + " " + body, i
            ok = ok or "hotpath-ok" in low
            if not cont:
                yield start, buf.lower(), ok
                buf, start, ok = "", None, False
            continue
        if low.startswith("!") or not s:
            continue
        # strip trailing comment (outside strings)
        code, q = [], None
        for ch in s:
            if q:
                code.append(ch)
                if ch == q:
                    q = None
            elif ch in "'\"":
                q = ch
                code.append(ch)
            elif ch == "!":
                break
            else:
                code.append(ch)
        c = "".join(code).rstrip()
        ok = ok or "hotpath-ok" in low
        cont = c.endswith("&")
        c = c.rstrip("&").strip()
        if c.startswith("&"):
            c = c[1:].strip()
        if start is None:
            start = i
        buf = (buf + " " + c).strip()
        if not cont:
            for part in split_semicolons(buf):
                yield start, part.lower(), ok
            buf, start, ok = "", None, False


def split_semicolons(s):
    out, cur, q = [], [], None
    for ch in s:
        if q:
            cur.append(ch)
            if ch == q:
                q = None
        elif ch in "'\"":
            q = ch
            cur.append(ch)
        elif ch == ";":
            out.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    out.append("".join(cur).strip())
    return [o for o in out if o]


RE_TYPE_BEGIN = re.compile(r"^type\s*(?:,\s*[\w\s,()]*)?(?:::)?\s*(\w+)\s*$")
RE_DECL = re.compile(r"^(type|class)\s*\(\s*(\w+|\*)\s*\)\s*(.*)$")
RE_INTR_DECL = re.compile(r"^(integer|real|logical|character|complex|double\s+precision|procedure)\b(.*)$")
RE_PROC = re.compile(r"^(?:(?:pure|elemental|recursive|impure|module|non_recursive)\s+)*"
                     r"(?:(?:type|class)\s*\(\s*\w+\s*\)\s+|(?:integer|real|logical|character)\s*(?:\([^)]*\))?\s+)?"
                     r"(?:(?:pure|elemental|recursive|impure|module)\s+)*"
                     r"(subroutine|function)\s+(\w+)\s*(?:\(([^)]*)\))?(.*)$")
RE_MODPROC = re.compile(r"^module\s+procedure\s+(\w+)\s*$")
RE_END = re.compile(r"^end\s*(subroutine|function|procedure|module|submodule|program|type|interface)?\b")


def decl_names(rest):
    """Variable names from the part after the type spec of a declaration."""
    if "::" in rest:
        attrs, names = rest.split("::", 1)
    else:
        attrs, names = "", rest
    out, depth, cur = [], 0, ""
    for ch in names:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    res = []
    for n in out:
        m = re.match(r"\s*(\w+)", n)
        if m:
            res.append(m.group(1))
    return attrs, res


class TypeTable:
    """Derived types by name, resolved through the `use` graph of the file being scanned (several
    modules define types with the same name, e.g. RTreeNode, SkipListNode)."""

    def __init__(self):
        self.defs = {}         # name -> {file basename: info}
        self.mod_file = {}     # module -> file basename
        self.file_uses = {}    # file basename -> set(module)
        self.cur_file = None
        self._cache = {}

    def define(self, name, f):
        return self.defs.setdefault(name, {}).setdefault(f, dict(comps={}, alloc=False, bindings=set()))

    def reach(self, f):
        if f in self._cache:
            return self._cache[f]
        order, seen, todo = [], {f}, [f]
        while todo:
            x = todo.pop(0)
            order.append(x)
            for m in sorted(self.file_uses.get(x, ())):
                y = self.mod_file.get(m)
                if y and y not in seen:
                    seen.add(y)
                    todo.append(y)
        self._cache[f] = order
        return order

    def get(self, name, default=None):
        cands = self.defs.get(name)
        if not cands:
            return default
        if self.cur_file:
            for f in self.reach(self.cur_file):
                if f in cands:
                    return cands[f]
        return next(iter(cands.values()))


class Model:
    def __init__(self):
        self.types = TypeTable()  # name -> dict(comps={name: type or None}, alloc=bool, bindings=set)
        self.procs = {}        # name -> dict(classdummy=bool, result_type=str|None, file)
        self.generic = {}      # generic name -> set(specific)
        self.binding_names = set()
        self.comp_names = set()

    def type_has_alloc(self, t, seen=None):
        t = t.lower()
        info = self.types.get(t)
        if not info:
            return False
        if info["alloc"]:
            return True
        seen = seen or set()
        if t in seen:
            return False
        seen.add(t)
        return any(ct and self.type_has_alloc(ct, seen) for ct in info["comps"].values())


def scan_definitions(files, model):
    for f in files:
        fb = os.path.basename(f)
        model.types.file_uses.setdefault(fb, set())
        in_type, tname, in_contains = False, None, False
        proc_stack = []  # (name, decls dict)
        interface_depth = 0
        pending_result = {}
        for ln, c, _ in logical_lines(f):
            if c.startswith("!$"):
                continue
            mm = re.match(r"^module\s+(\w+)\s*$", c)
            if mm and mm.group(1) != "procedure":
                model.types.mod_file[mm.group(1)] = fb
            mm = re.match(r"^submodule\s*\(\s*(\w+)", c)
            if mm:
                model.types.file_uses[fb].add(mm.group(1))
            mm = re.match(r"^use\s*(?:,\s*\w+\s*)?(?:::)?\s*(\w+)", c)
            if mm:
                model.types.file_uses[fb].add(mm.group(1))
            if in_type:
                if re.match(r"^end\s*type\b", c):
                    in_type = False
                    continue
                if c == "contains":
                    in_contains = True
                    continue
                if in_contains:
                    m = re.match(r"^(procedure|generic|final)\b[^:]*::\s*(.*)$", c)
                    if m:
                        for part in m.group(2).split(","):
                            bn = part.split("=>")[0].strip()
                            if bn:
                                tinfo["bindings"].add(bn)
                                model.binding_names.add(bn)
                    continue
                d = RE_DECL.match(c)
                if d:
                    attrs, names = decl_names(d.group(3))
                    for n in names:
                        tinfo["comps"][n] = d.group(2)
                        model.comp_names.add(n)
                    if "allocatable" in attrs:
                        tinfo["alloc"] = True
                    continue
                d = RE_INTR_DECL.match(c)
                if d:
                    attrs, names = decl_names(d.group(2))
                    for n in names:
                        tinfo["comps"][n] = None
                        model.comp_names.add(n)
                    if "allocatable" in attrs:
                        tinfo["alloc"] = True
                continue
            m = RE_TYPE_BEGIN.match(c)
            if m and not c.startswith("type(") and not c.startswith("type ("):
                tname = m.group(1)
                if tname in ("is",):
                    continue
                in_type, in_contains = True, False
                tinfo = model.types.define(tname, fb)
                continue
            if c.startswith("interface") or c.startswith("abstract interface"):
                mi = re.match(r"^interface\s+(\w+)", c)
                interface_depth += 1
                cur_generic = mi.group(1) if mi else None
                model._cur_generic = cur_generic
                continue
            if re.match(r"^end\s*interface", c):
                interface_depth = max(0, interface_depth - 1)
                model._cur_generic = None
                continue
            if interface_depth and getattr(model, "_cur_generic", None):
                mm = re.match(r"^module\s+procedure\s+(.*)$", c)
                if mm:
                    model.generic.setdefault(model._cur_generic, set()).update(
                        x.strip() for x in mm.group(1).split(",") if x.strip())
                    continue
            p = RE_PROC.match(c)
            if p and not c.startswith("end"):
                name = p.group(2)
                args = [a.strip() for a in (p.group(3) or "").split(",") if a.strip()]
                rm = re.search(r"result\s*\(\s*(\w+)\s*\)", p.group(4) or "")
                res = rm.group(1) if rm else (name if p.group(1) == "function" else None)
                pre = re.match(r"^.*?\b(?:type|class)\s*\(\s*(\w+)\s*\)\s+.*function", c)
                info = model.procs.setdefault(name, dict(classdummy=False, result_type=None, file=f))
                if pre:
                    info["result_type"] = pre.group(1)
                proc_stack.append((name, set(args), res))
                continue
            if RE_MODPROC.match(c):
                proc_stack.append((RE_MODPROC.match(c).group(1), set(), None))
                continue
            if RE_END.match(c) and proc_stack and re.match(r"^end\s*(subroutine|function|procedure)?\s*(\w+)?\s*$", c):
                proc_stack.pop()
                continue
            d = RE_DECL.match(c)
            if d and proc_stack:
                name, args, res = proc_stack[-1]
                attrs, names = decl_names(d.group(3))
                for n in names:
                    if d.group(1) == "class" and n in args:
                        model.procs[name]["classdummy"] = True
                    if res and n == res and d.group(1) == "type":
                        model.procs[name]["result_type"] = d.group(2)
                    if res and n == res and "allocatable" in attrs:
                        model.procs[name]["result_alloc"] = True
                continue
            d = RE_INTR_DECL.match(c)
            if d and proc_stack and "allocatable" in c:
                name, args, res = proc_stack[-1]
                attrs, names = decl_names(d.group(2))
                if res and res in names and "allocatable" in attrs:
                    model.procs[name]["result_alloc"] = True


RE_OMP_START = re.compile(r"^!\$omp\s+(parallel|do|loop|taskloop|target|teams|distribute|simd)\b(.*)$")


def region_kind(c):
    m = RE_OMP_START.match(c)
    if not m:
        return None
    words = (m.group(1) + " " + m.group(2)).split()
    head = []
    for w in words:
        w = w.split("(")[0]
        if w in ("parallel", "do", "loop", "taskloop", "target", "teams", "distribute", "simd", "for"):
            head.append(w)
        else:
            break
    if not head:
        return None
    if head[0] == "target" and len(words) > 1 and words[1].split("(")[0] in ("data", "enter", "exit", "update"):
        return None
    loopish = head[-1] in ("do", "loop", "taskloop", "distribute", "simd")
    return " ".join(head), loopish


RE_DO = re.compile(r"^(?:\w+\s*:\s*)?do\b(?!\s*=)")
RE_ENDDO = re.compile(r"^end\s*do\b")


def audit_file(f, model, bodies):
    """Scan one file: findings inside its OpenMP regions, plus the procedures called from those
    regions (returned as callee requests) and every procedure body (stored in `bodies`)."""
    lines = list(logical_lines(f))
    base = os.path.basename(f)
    model.types.cur_file = base
    fscore, area = 3, "other"
    for rx, sc, ar in HOT_FILES:
        if re.match(rx, base):
            fscore, area = sc, ar
            break
    findings, calls = [], []
    scope_decls = [dict()]     # list of dict var->(kind,type)
    scope_names = ["<module>"]
    scope_start = [0]
    n = len(lines)
    covered = set()
    for i in range(n):
        ln, c, ok = lines[i]
        p = RE_PROC.match(c) if not c.startswith("!$") else None
        if p and not c.startswith("end"):
            scope_decls.append(dict())
            scope_names.append(p.group(2))
            scope_start.append(i)
        elif not c.startswith("!$") and RE_MODPROC.match(c):
            scope_decls.append(dict())
            scope_names.append(RE_MODPROC.match(c).group(1))
            scope_start.append(i)
        elif re.match(r"^end\s*(subroutine|function|procedure)\b", c) or (c == "end" and len(scope_decls) > 1):
            if len(scope_decls) > 1:
                decls = {}
                for sd in scope_decls:
                    decls.update(sd)
                bodies.setdefault(scope_names[-1], []).append(
                    (base, fscore, area, lines[scope_start[-1] + 1:i], decls))
                scope_decls.pop()
                scope_names.pop()
                scope_start.pop()
        else:
            d = RE_DECL.match(c)
            if d:
                _, names = decl_names(d.group(3))
                for nm in names:
                    scope_decls[-1][nm] = (d.group(1), d.group(2))
            else:
                d = RE_INTR_DECL.match(c)
                if d and "::" in c:
                    _, names = decl_names(d.group(2))
                    for nm in names:
                        scope_decls[-1][nm] = ("intrinsic", None)
        rk = region_kind(c) if c.startswith("!$omp") else None
        if rk and i not in covered:
            kind, loopish = rk
            end = find_region_end(lines, i, kind, loopish)
            decls = {}
            for sd in scope_decls:
                decls.update(sd)
            for j, lj, cat, what, inloop in scan_body(lines[i + 1:end], decls, model, loopish, ok):
                covered.add(i + 1 + j)
                if cat == "CALL":
                    calls.append(dict(file=base, line=lj, region_line=ln, region=kind, routine=scope_names[-1],
                                      area=area, fscore=fscore, callee=what, inloop=inloop))
                    continue
                findings.append(dict(file=base, line=lj, region_line=ln, region=kind,
                                     routine=scope_names[-1], cat=cat, what=what, area=area,
                                     score=score_of(fscore, scope_names[-1], cat)))
            for j in range(i + 1, end):
                covered.add(j)
    return findings, calls


def scan_body(blines, decls, model, loopish, exempt):
    """Yield (index, lineno, cat, what, inloop) for one region body or procedure body."""
    dodepth = 0
    ifstack = []
    moved = set()   # allocate(tmp(..)) + move_alloc(tmp, x) = capacity growth
    for _, cj, _ in blines:
        mm = re.match(r"^call\s+move_alloc\s*\(\s*(?:from\s*=\s*)?([\w%()]+)", cj)
        if mm:
            moved.add(mm.group(1))
    dovars = []
    for j, (lj, cj, okj) in enumerate(blines):
        if RE_DO.match(cj):
            dodepth += 1
            mv = re.match(r"^(?:\w+\s*:\s*)?do\s+(\w+)\s*=", cj)
            dovars.append(mv.group(1) if mv else "")
        elif RE_ENDDO.match(cj):
            dodepth -= 1
            if dovars:
                dovars.pop()
        mif = re.match(r"^(?:\w+\s*:\s*)?if\s*\((.*)\)\s*then$", cj)
        if mif:
            ifstack.append(mif.group(1))
        elif re.match(r"^end\s*if\b", cj) and ifstack:
            ifstack.pop()
        inloop = loopish or dodepth > 0
        if okj or exempt:
            continue
        grow = any(re.search(r"\b(size|ubound|allocated)\s*\(|cap", x) for x in ifstack)
        ma = re.match(r"^allocate\s*\(\s*(\w+)", cj)
        if (ma and ma.group(1) in moved) or cj.startswith("call move_alloc"):
            grow = True
        for cat, what in check_line(cj, decls, model):
            if cat == "FSHARE":
                if any(v in ("tid", "me", "ithread", "thread_id") for v in dovars):
                    continue            # the loop runs over the threads' slots themselves
                if not inloop:
                    cat = "FSHARE1"     # once per thread
            if cat == "ALLOC":
                if grow or re.match(r"^if\s*\(.*\b(size|ubound|allocated)\s*\(", cj):
                    cat = "GROW"   # amortised capacity growth
                elif not inloop:
                    cat = "ALLOC1"  # once per thread (outside the work loop)
            yield j, lj, cat, what, inloop


def expand_callees(calls, bodies, model, depth):
    """Findings inside procedures called (to `depth` levels) from OpenMP regions."""
    out, seen = [], set()
    frontier = [(c, c["callee"], [c["callee"]], c["file"]) for c in calls]
    for _ in range(depth):
        nxt = []
        for c, name, chain, fromfile in frontier:
            cands = bodies.get(name, [])
            same = [b for b in cands if b[0] == fromfile]   # same-named procedures in other
            for (base, fsc, ar, blines, decls) in (same or cands):   # modules: prefer the caller's
                key = (c["file"], c["region_line"], base, name)
                if key in seen:
                    continue
                seen.add(key)
                model.types.cur_file = base
                for j, lj, cat, what, inloop in scan_body(blines, decls, model, False, False):
                    if cat == "CALL":
                        if what != name:
                            nxt.append((c, what, chain + [what], base))
                        continue
                    if cat in ("ALLOC1",):
                        cat = "ALLOC"   # once per call of the callee = per iteration of the caller
                    if cat == "ALLOC" and not c["inloop"]:
                        cat = "ALLOC1"
                    out.append(dict(file=c["file"], line=c["line"], region_line=c["region_line"], region=c["region"],
                                    routine=c["routine"], cat="c:" + cat, area=c["area"],
                                    what="via %s -> %s:%d %s" % (">".join(chain), base, lj, what),
                                    score=score_of(c["fscore"], c["routine"], cat) - len(chain)))
        frontier = nxt
    return out


def score_of(fscore, routine, cat):
    s = fscore
    if s > 0 and HOT_ROUTINE.search(routine or ""):
        s += 1
    if cat in ("CLASS", "TBP", "ACOPY", "AFUNC", "ARES", "FSHARE"):
        s += 1
    if cat in ("ALLOC1", "GROW", "FSHARE1"):
        s -= 4
    return s


def find_region_end(lines, i, kind, loopish):
    n = len(lines)
    first = kind.split()[0]
    if loopish and not kind.startswith("parallel") or (loopish and kind in ("parallel do", "parallel loop",
                                                                             "parallel do simd")) or kind.startswith("target teams") or kind == "target parallel do":
        # region = following DO loop (or explicit end directive)
        j = i + 1
        while j < n and lines[j][1].startswith("!$"):
            j += 1
        if j < n and RE_DO.match(lines[j][1]):
            depth = 0
            for k in range(j, n):
                ck = lines[k][1]
                if RE_DO.match(ck):
                    depth += 1
                elif RE_ENDDO.match(ck):
                    depth -= 1
                    if depth == 0:
                        return k + 1
            return n
    # block region: matching !$omp end <first word>
    depth = 0
    for k in range(i, n):
        ck = lines[k][1]
        if ck.startswith("!$omp"):
            words = ck[5:].split()
            if words and words[0] == first:
                rk = region_kind(ck)
                if rk:
                    depth += 1
            elif len(words) > 1 and words[0] == "end" and words[1] == first:
                depth -= 1
                if depth == 0:
                    return k
    return min(n, i + 1)


RE_CALL = re.compile(r"^call\s+([\w%()\s,:]*?)\s*(?:\(|$)")
RE_IDENT_CALL = re.compile(r"\b([a-z_]\w*)\s*\(")
RE_TBP = re.compile(r"%\s*(\w+)\s*\(")


def var_type_of(expr, decls, model):
    """Derived type of a designator like a, a(i), a%b, a(i)%b(j); None if intrinsic/unknown."""
    expr = re.sub(r"\([^()]*\)", "", expr)
    while "(" in expr:
        expr2 = re.sub(r"\([^()]*\)", "", expr)
        if expr2 == expr:
            break
        expr = expr2
    parts = [p.strip() for p in expr.split("%")]
    if not parts or not re.match(r"^\w+$", parts[0]):
        return None
    d = decls.get(parts[0])
    if not d or d[0] == "intrinsic":
        return None
    t = d[1]
    for comp in parts[1:]:
        info = model.types.get((t or "").lower())
        if not info or comp not in info["comps"]:
            return None
        t = info["comps"][comp]
        if t is None:
            return None
    return t


def is_binding(base, name, decls, model):
    t = var_type_of(base, decls, model)
    if t:
        info = model.types.get(t.lower())
        return bool(info) and name in info["bindings"]
    return name in model.binding_names and name not in model.comp_names


def proc_is_poly(name, model):
    info = model.procs.get(name)
    if info and info["classdummy"]:
        return True
    for s in model.generic.get(name, ()):
        si = model.procs.get(s)
        if si and si["classdummy"]:
            return True
    return False


def proc_ret_alloc(name, model):
    cands = [name] + list(model.generic.get(name, ()))
    for s in cands:
        si = model.procs.get(s)
        if si and si["result_type"] and model.type_has_alloc(si["result_type"]):
            return si["result_type"]
    return None


def check_line(c, decls, model):
    out = []
    if c.startswith("!$"):
        return out
    s = re.sub(r"'[^']*'|\"[^\"]*\"", "''", c)
    # strip leading if (...) for one-line if statements
    m = re.match(r"^(?:\w+\s*:\s*)?if\s*\(", s)
    if m:
        depth, k = 1, m.end()
        while k < len(s) and depth:
            depth += {"(": 1, ")": -1}.get(s[k], 0)
            k += 1
        cond, stmt = s[m.end():k - 1], s[k:].strip()
        if stmt.startswith("then"):
            stmt = ""
        out += check_expr(cond, decls, model)
        if stmt:
            out += check_line(stmt, decls, model)
        return out
    if re.match(r"^(allocate|deallocate)\s*\(", s) or re.match(r"^call\s+move_alloc\b", s):
        out.append(("ALLOC", s[:70]))
        return out
    if re.search(r"\bget_environment_variable\b|\bgetenv\b", s):
        out.append(("GETENV", s[:70]))
    # per-thread slot of a shared array written in the loop: x(tid) = ..., x(tid)%n = ...,
    # call push(x(tid), ...) -- neighbouring threads' slots share cache lines (false sharing)
    if re.match(r"^\w+\s*\(\s*(tid|me|ithread|thread_id)\s*(?:[+-]\s*1\s*)?\)\s*(?:%\s*\w+\s*)?(?:\([^=]*\))?\s*=(?![=>])", s) \
            or re.match(r"^call\s+\w+\s*\(\s*\w+\s*\(\s*(tid|me|ithread|thread_id)\s*(?:[+-]\s*1\s*)?\)\s*[,)]", s):
        out.append(("FSHARE", s[:70]))
    cm = re.match(r"^call\s+(.*)$", s)
    if cm:
        target = cm.group(1)
        head = re.match(r"^([\w%()\s,:+\-*]*?)\s*(\(.*)?$", target)
        callee = target.split("(")[0].strip() if "%" not in target.split("(")[0] else None
        tbp = re.match(r"^(.*)%\s*(\w+)\s*(\(|$)", target.split("(")[0] if "%" in target.split("(")[0] else "")
        if "%" in target.split("(")[0]:
            pass
        # type-bound call: last % before the argument list
        mt = re.match(r"^(.+)%\s*(\w+)\s*(?:\((.*)\))?\s*$", target.split("(")[0] + (
            "(" + target.split("(", 1)[1] if "(" in target else ""))
        if mt and is_binding(mt.group(1), mt.group(2), decls, model):
            out.append(("TBP", "call ...%" + mt.group(2)))
            args = mt.group(3) or ""
        else:
            name = target.split("(")[0].strip()
            out.append(("CALL", name))
            if proc_is_poly(name, model):
                out.append(("CLASS", "call " + name))
            args = target[len(target.split("(")[0]):]
        out += check_expr(args, decls, model)
        return out
    # assignment
    am = re.match(r"^((?:\w+\s*(?:\([^=]*?\))?\s*%\s*)*\w+\s*(?:\([^=]*?\))?)\s*=(?![=>])(.*)$", s)
    if am and not re.match(r"^(do|if|where|forall|select|case)\b", s):
        lhs, rhs = am.group(1), am.group(2)
        t = var_type_of(lhs, decls, model)
        if t and model.type_has_alloc(t):
            # whole-object assignment (no subscript triplet into an intrinsic comp)
            out.append(("ACOPY", "%s = ... (type %s)" % (lhs.strip()[:30], t)))
        out += check_expr(rhs, decls, model)
        return out
    out += check_expr(s, decls, model)
    return out


RE_OPND = re.compile(r"(\w+(?:\s*\([^()]*\))?(?:\s*%\s*\w+(?:\s*\([^()]*\))?)*)\s*(==|/=|\.eq\.|\.ne\.|\+|\*)(?![*=])")


def check_expr(e, decls, model):
    out = []
    for m in RE_OPND.finditer(e):
        op = {".eq.": "==", ".ne.": "/="}.get(m.group(2), m.group(2))
        t = var_type_of(m.group(1), decls, model)
        if t:
            info = model.types.get(t.lower())
            if info and "operator(%s)" % op in info["bindings"]:
                out.append(("TBP", "%s %s ... (type-bound operator of %s)" % (m.group(1)[:25], op, t)))
    for m in re.finditer(r"([\w%]+(?:\([^()]*\))?(?:%\w+(?:\([^()]*\))?)*)%\s*(\w+)\s*\(", e):
        if is_binding(m.group(1), m.group(2), decls, model):
            out.append(("TBP", "...%" + m.group(2) + "()"))
    for m in RE_IDENT_CALL.finditer(e):
        nm = m.group(1)
        if nm in KEYWORDS or nm in decls:
            continue
        pre = e[:m.start()].rstrip()
        if pre.endswith("%"):
            continue
        if nm in model.procs:
            out.append(("CALL", nm))
        if proc_is_poly(nm, model):
            out.append(("CLASS", nm + "()"))
        rt = proc_ret_alloc(nm, model)
        if rt:
            out.append(("AFUNC", "%s() -> type(%s)" % (nm, rt)))
        elif any(model.procs.get(x, {}).get("result_alloc") for x in [nm] + list(model.generic.get(nm, ()))):
            out.append(("ARES", "%s() -> allocatable result" % nm))
    return out


def main():
    argv = sys.argv[1:]
    opts = {a for a in argv if a.startswith("--")}
    min_score = 5
    for a in argv:
        if a.startswith("--min-score="):
            min_score = int(a.split("=", 1)[1])
    pos = [a for a in argv if not a.startswith("--")]
    src = pos[0] if pos and os.path.isdir(pos[0]) else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    only = [p for p in pos if p.endswith(".f90")]
    files = sorted(glob.glob(os.path.join(src, "*.f90")))
    model = Model()
    scan_definitions(files, model)
    targets = [os.path.join(src, os.path.basename(o)) for o in only] if only else files
    depth = 2
    for a in argv:
        if a.startswith("--depth="):
            depth = int(a.split("=", 1)[1])
    bodies, allf, calls = {}, [], []
    tset = set(targets)
    for f in files:
        fi, ca = audit_file(f, model, bodies)
        if f in tset:
            allf += fi
            calls += ca
    allf += expand_callees(calls, bodies, model, depth)
    shown = [x for x in allf if "--all" in opts or x["score"] >= min_score]
    shown.sort(key=lambda x: (-x["score"], x["file"], x["line"]))
    if "--tsv" in opts:
        print("score\tarea\tcat\tfile:line\tregion@line\troutine\twhat")
        for x in shown:
            print("%d\t%s\t%s\t%s:%d\t%s@%d\t%s\t%s" % (x["score"], x["area"], x["cat"], x["file"], x["line"],
                                                     x["region"], x["region_line"], x["routine"], x["what"]))
    else:
        for x in shown:
            print("%2d %-8s %-6s %s:%d  [%s @%d in %s]  %s" % (x["score"], x["area"], x["cat"], x["file"], x["line"],
                                                               x["region"], x["region_line"], x["routine"], x["what"]))
    from collections import Counter
    cnt = Counter(x["cat"] for x in shown)
    print("# hotpath_audit: %d finding(s) with score >= %d (%s); %d total in %d file(s)" % (
        len(shown), min_score, ", ".join("%s=%d" % kv for kv in sorted(cnt.items())) or "none",
        len(allf), len(targets)), file=sys.stderr)
    sys.exit(len(shown) if "--strict" in opts else 0)


if __name__ == "__main__":
    main()
