#!/usr/bin/env python3
"""Round trip + KLayout XOR of db_def2oasis / db_oasis2def over a corpus of SKY130 DEFs.

  python3 run_corpus.py LIST WORKDIR [--jobs N] [--big-jobs N] [--no-xor] [--only SUBSTR]

LIST: one design per line, "DEF | lef[,lef...] | gds[,gds...] [| flow.gds]" (blank and '#' lines are skipped;
"@IIC" in a LEF/GDS field expands to the IIC-OSIC-TOOLS 2026.08 SKY130 HD files). Per DEF:
  1 DEF -> oas1.oas (--check-connectivity, --rewrite-def): model rewrite EQUAL to the DEF
  2 oas1 -> def2.def + LEFs: def2 EQUAL to the DEF, every LEF EQUAL
  3 def2 + rebuilt LEFs -> oas2.oas: byte-identical to oas1
  4 KLayout LEF/DEF reader on the original DEF (same LEFs, GDS, map) -> ref.gds; XOR oas1 vs ref = 0, labels equal
  5 (flow.gds given) XOR oas1 vs the flow's KLayout GDS = 0, labels equal
Writes WORKDIR/results.json and a table; exit status = number of failed designs.
"""
import gzip, json, os, shutil, subprocess, sys, time, concurrent.futures as cf

HERE = os.path.dirname(os.path.abspath(__file__))
DB = os.path.abspath(os.path.join(HERE, "..", ".."))
IIC = os.environ.get("SKY130_HD_IIC", "/scratch1/skoranne/OSS_EDA_TOOLS/pdks/sky130A_iic2026.08")
IIC_LEFS = [IIC + "/sky130_fd_sc_hd__nom.tlef", IIC + "/sky130_ef_sc_hd.lef", IIC + "/sky130_fd_sc_hd.lef"]
IIC_GDS = [IIC + "/sky130_fd_sc_hd.gds"]
KLH = os.environ.get("KLAYOUT_HOME", "/scratch1/skoranne/OSS_EDA_TOOLS/klayout-0.30.3/bin-release")
KENV = dict(os.environ, LD_LIBRARY_PATH=":".join([KLH, "/usr/local/lib64", "/scratch1/skoranne/intel/oneapi/compiler/2025.0/lib",
            "/scratch1/skoranne/intel/oneapi/tbb/2022.0/lib", "/scratch1/skoranne/CAD/CONDA/envs/idp/lib", os.environ.get("LD_LIBRARY_PATH", "")]))
MAP = os.path.join(HERE, "data", "sky130A.map")


def run(cmd, log, env=None):
    """run under /usr/bin/time; returns (rc, seconds, maxrss_MB)"""
    with open(log, "w") as f:
        rc = subprocess.call(["/usr/bin/time", "-f", "TIME %e %M"] + cmd, stdout=f, stderr=subprocess.STDOUT, env=env)
    t, m = 0.0, 0
    for line in open(log, errors="replace"):
        if line.startswith("TIME "):
            t, m = float(line.split()[1]), int(line.split()[2]) // 1024
    return rc, t, m


def plain(path, inp):
    """gunzip a .gz LEF/GDS into the work dir (the rebuilt LEF keeps the base name)"""
    if not path.endswith(".gz"):
        return path
    out = os.path.join(inp, os.path.basename(path)[:-3])
    if not os.path.exists(out):
        with gzip.open(path, "rb") as a, open(out, "wb") as b:
            shutil.copyfileobj(a, b)
    return out


def expand(field, iic):
    out = []
    for x in field.split(","):
        x = x.strip()
        if x == "@IIC":
            out += iic
        elif x:
            out.append(x)
    return out


def one(spec, work, do_xor):
    deff, lefs, gdss, flow = spec
    name = os.path.relpath(deff, "/scratch1/skoranne/DESIGNS").replace("/", "__")
    w = os.path.join(work, name)
    os.makedirs(os.path.join(w, "lef2"), exist_ok=True)
    os.makedirs(os.path.join(w, "in"), exist_ok=True)
    r = {"def": deff, "design": design_of(deff), "size_mb": round(os.path.getsize(deff) / 1e6, 1), "checks": {}, "notes": []}
    ck = r["checks"]
    lefs = [plain(x, os.path.join(w, "in")) for x in lefs]
    gdss = [plain(x, os.path.join(w, "in")) for x in gdss]
    la = sum((["--lef", x] for x in lefs), [])
    ga = sum((["--cells", x] for x in gdss), [])
    rc, t, m = run([DB + "/db_def2oasis", deff, w + "/oas1.oas"] + la + ga + ["--map", MAP, "--check-connectivity", "--rewrite-def", w + "/rewrite.def"], w + "/d2o_1.log")
    r["d2o_s"], r["d2o_mb"] = t, m
    log = open(w + "/d2o_1.log", errors="replace").read()
    for line in log.splitlines():
        if line.startswith("OASIS ") or line.startswith("  ") and "paths" in line:
            r["notes"].append(line.strip()[:200])
        if line.startswith("connectivity:"):
            r["connectivity"] = line.strip()
        if line.startswith("DEF ") and "components" in line:
            r["def_summary"] = line.strip()[:200]
    r["warnings"] = sorted(set(l.split(":")[0][:120] for l in log.splitlines() if l.startswith("WARNING")))[:10]
    if rc:
        ck["d2o"] = "FAIL rc=%d" % rc
        return name, r
    ck["rewrite"] = "EQUAL" if subprocess.call(["python3", HERE + "/defdiff.py", deff, w + "/rewrite.def"], stdout=open(w + "/rewrite.diff", "w")) == 0 else "DIFF"
    rc, t, m = run([DB + "/db_oasis2def", w + "/oas1.oas", w + "/def2.def", "--lef-dir", w + "/lef2"], w + "/o2d.log")
    r["o2d_s"], r["o2d_mb"] = t, m
    if rc:
        ck["o2d"] = "FAIL rc=%d" % rc
        return name, r
    ck["def2"] = "EQUAL" if subprocess.call(["python3", HERE + "/defdiff.py", deff, w + "/def2.def"], stdout=open(w + "/def2.diff", "w")) == 0 else "DIFF"
    lef2 = [os.path.join(w, "lef2", os.path.basename(x)) for x in lefs]
    ok = all(subprocess.call(["python3", HERE + "/defdiff.py", "--lef", a, b], stdout=open(w + "/lef2.diff", "a")) == 0 for a, b in zip(lefs, lef2))
    ck["lef2"] = "EQUAL" if ok else "DIFF"
    rc, t, m = run([DB + "/db_def2oasis", w + "/def2.def", w + "/oas2.oas"] + sum((["--lef", x] for x in lef2), []) + ga + ["--map", MAP], w + "/d2o_2.log")
    ck["oas2"] = ("IDENTICAL" if subprocess.call(["cmp", "-s", w + "/oas1.oas", w + "/oas2.oas"]) == 0 else "DIFFERENT") if rc == 0 else "FAIL rc=%d" % rc
    r["oas_mb"] = round(os.path.getsize(w + "/oas1.oas") / 1e6, 2)
    if not do_xor:
        return name, r
    kl = KLH + "/klayout"
    rc, t, m = run([kl, "-b", "-r", HERE + "/kl_def2gds.py", "-rd", "def=" + deff, "-rd", "lefs=" + ",".join(lefs), "-rd", "map=" + MAP,
                    "-rd", "gds=" + ",".join(gdss), "-rd", "out=" + w + "/ref.gds"], w + "/kl_ref.log", KENV)
    if rc or not os.path.exists(w + "/ref.gds"):
        # KLayout's DEF reader rejects an empty routing statement ("+ ROUTED ;", OpenLane PDN stage
        # output). It carries no geometry: read a copy without it for the reference.
        san = sanitize(deff, os.path.join(w, "in"))
        if san:
            r["notes"].append("reference read from a copy without empty '+ ROUTED' statements (KLayout rejects them)")
            rc, t, m = run([kl, "-b", "-r", HERE + "/kl_def2gds.py", "-rd", "def=" + san, "-rd", "lefs=" + ",".join(lefs), "-rd", "map=" + MAP,
                            "-rd", "gds=" + ",".join(gdss), "-rd", "out=" + w + "/ref.gds"], w + "/kl_ref2.log", KENV)
    r["klref_s"] = t
    if rc or not os.path.exists(w + "/ref.gds"):
        ck["xor_ref"] = "KLAYOUT READ FAIL"
    else:
        top = r.get("design")
        rc, t, m = run([kl, "-b", "-r", HERE + "/kl_xor.py", "-rd", "a=" + w + "/oas1.oas", "-rd", "b=" + w + "/ref.gds",
                        "-rd", "labels=1"] + (["-rd", "top_a=" + top, "-rd", "top_b=" + top] if top else []), w + "/xor_ref.log", KENV)
        r["xor_ref_s"], r["xor_ref_mb"] = t, m
        ck["xor_ref"] = xor_verdict(w + "/xor_ref.log")
    if flow:
        top = r.get("design")
        rc, t, m = run([kl, "-b", "-r", HERE + "/kl_xor.py", "-rd", "a=" + w + "/oas1.oas", "-rd", "b=" + flow, "-rd", "labels=1"]
                       + (["-rd", "top_a=" + top, "-rd", "top_b=" + top] if top else []), w + "/xor_flow.log", KENV)
        r["xor_flow_s"] = t
        ck["xor_flow"] = xor_verdict(w + "/xor_flow.log")
    return name, r


def sanitize(deff, inp):
    import re
    op = gzip.open if deff.endswith(".gz") else open
    txt = op(deff, "rt", errors="surrogateescape").read()
    out, n = re.subn(r"\+\s+ROUTED\s*(?=;|\+)", "", txt)
    if not n:
        return None
    p = os.path.join(inp, "sanitized.def")
    open(p, "w", errors="surrogateescape").write(out)
    return p


def xor_verdict(log):
    s = open(log, errors="replace").read()
    lab = [l for l in s.splitlines() if l.startswith("LABELS")]
    res = [l for l in s.splitlines() if l.startswith("XOR RESULT")]
    nl = sum(1 for l in s.splitlines() if l.endswith(" OK"))
    if not res:
        return "NO RESULT"
    return ("PASS" if "PASS" in res[0] and (not lab or "OK" in lab[0]) else "FAIL") + " (%d layers%s)" % (nl, "; " + lab[0] if lab else "")


def design_of(deff):
    op = gzip.open if deff.endswith(".gz") else open
    with op(deff, "rt", errors="replace") as f:
        for line in f:
            t = line.split()
            if len(t) >= 2 and t[0] == "DESIGN":
                return t[1]
    return None


def main():
    a = sys.argv[1:]
    opt = lambda k, d: (a.pop(a.index(k) + 1), a.remove(k))[0] if k in a else d
    jobs, big_jobs = int(opt("--jobs", 6)), int(opt("--big-jobs", 1))
    only = opt("--only", "")
    do_xor = "--no-xor" not in a
    a = [x for x in a if x != "--no-xor"]
    lst, work = a[0], os.path.abspath(a[1])
    os.makedirs(work, exist_ok=True)
    specs = []
    for line in open(lst):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        f = [x.strip() for x in line.split("|")]
        if only and only not in f[0]:
            continue
        specs.append((f[0], expand(f[1], IIC_LEFS), expand(f[2], IIC_GDS), f[3] if len(f) > 3 and f[3] else None))
    res_path = os.path.join(work, "results.json")
    results = json.load(open(res_path)) if os.path.exists(res_path) else {}

    def go(spec):
        t0 = time.time()
        try:
            n, r = one(spec, work, do_xor)
        except Exception as e:  # keep going
            n, r = spec[0], {"def": spec[0], "checks": {"driver": "EXCEPTION %s" % e}}
        r["wall_s"] = round(time.time() - t0, 1)
        results[n] = r
        json.dump(results, open(res_path, "w"), indent=1)
        print("%-90s %s" % (n[:90], " ".join("%s=%s" % kv for kv in r["checks"].items())), flush=True)

    small = [s for s in specs if os.path.getsize(s[0]) < 60e6]
    big = [s for s in specs if os.path.getsize(s[0]) >= 60e6]
    for grp, nj in ((small, jobs), (big, big_jobs)):
        with cf.ThreadPoolExecutor(nj) as ex:
            list(ex.map(go, sorted(grp, key=lambda s: os.path.getsize(s[0]))))
    bad = [n for n, r in results.items() if any(not (v.startswith("EQUAL") or v.startswith("IDENTICAL") or v.startswith("PASS")) for v in r["checks"].values())]
    print("designs: %d, failing: %d" % (len(results), len(bad)))
    for n in bad:
        print("  FAIL", n, results[n]["checks"])
    sys.exit(len(bad))


if __name__ == "__main__":
    main()
