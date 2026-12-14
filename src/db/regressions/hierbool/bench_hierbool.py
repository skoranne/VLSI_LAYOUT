#!/usr/bin/env python3
"""HPLAN H0/H6 benchmark harness for db_hierbool.

Runs a list of (file, op, A, B) cases, records wall time, peak RSS and the engine's own
statistics together with the git revision, compiler and host, and appends one JSON line per
case to a results file.  With budgets (--max-sec / --max-rss-mb, or per case in a case file),
a case over budget counts as a failure, so this doubles as the large-OASIS tier.

  bench_hierbool.py [--bin db_hierbool] [--out bench.jsonl] [--cases cases.txt]
                    [--max-sec S] [--max-rss-mb M] [--verify] [--tmp DIR]

Case file: one case per line, `file op A B [max_sec] [max_rss_mb]`; `#` starts a comment;
`$VAR` is expanded from the environment.  Without --cases the MW4x4_HIER default set is used
(cases whose file is missing are skipped and reported as such).

Exit status: number of failed cases (engine error, verify mismatch or budget exceeded).
"""
import argparse, json, os, platform, re, resource, socket, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

MW = "/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/MW4x4_FLAT_DATA/MW4x4_HIER.oas"
DEFAULT_CASES = [
    # file, op, A, B, max_sec, max_rss_mb  (budgets: GB10, 20 threads, ~1.5x the 2026-12-14 numbers)
    (MW, "AND", "66:20", "65:20", 20, 2600),
    (MW, "AND", "68:20", "67:20", 70, 5200),
    (MW, "OR",  "68:20", "67:20", 25, 5200),
    (MW, "NOT", "66:20", "65:20", 20, 2600),
]


def sh(cmd, cwd=None):
    try:
        return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=30).stdout.strip()
    except Exception:
        return ""


def environment(binpath):
    rev = sh(["git", "rev-parse", "--short", "HEAD"], cwd=SRC)
    dirty = sh(["git", "status", "--porcelain", "--untracked-files=no"], cwd=SRC)
    cxx = sh(["g++", "--version"]).splitlines()
    return {
        "rev": rev + ("+dirty" if dirty else ""),
        "branch": sh(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=SRC),
        "compiler": cxx[0] if cxx else "",
        "host": socket.gethostname(),
        "machine": platform.machine(),
        "cpus": os.cpu_count(),
        "omp_threads": os.environ.get("OMP_NUM_THREADS", ""),
        "bin": os.path.abspath(binpath),
        "date": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }


def read_cases(path):
    cases = []
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            t = os.path.expandvars(line).split()
            if len(t) < 4:
                sys.exit(f"bad case line: {line}")
            ms = float(t[4]) if len(t) > 4 else None
            mr = float(t[5]) if len(t) > 5 else None
            cases.append((t[0], t[1], t[2], t[3], ms, mr))
    return cases


STAT_RE = re.compile(r"(\w+)=([0-9.]+)")


def run_case(args, env, case, idx):
    fn, op, a, b, ms, mr = case
    max_sec = args.max_sec if args.max_sec is not None else ms
    max_rss = args.max_rss_mb if args.max_rss_mb is not None else mr
    rec = {"case": f"{os.path.basename(fn)}:{op}:{a}:{b}", "file": fn, "op": op, "a": a, "b": b,
           "max_sec": max_sec, "max_rss_mb": max_rss, **env}
    if not os.path.exists(fn):
        rec["status"] = "SKIP"
        rec["reason"] = "input missing"
        return rec, False
    out = os.path.join(args.tmp, f"bench_{idx}.oas")
    cmd = [args.bin, fn, out, op, a, b, "100:0"]
    if args.verify:
        cmd.append("--verify")
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log, _ = p.communicate()
    # RUSAGE_CHILDREN is a running maximum; main() runs every case in its own process, so it is per case
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    rec["sec"] = round(time.time() - t0, 3)
    rec["peak_rss_mb"] = round(ru.ru_maxrss / 1024.0, 1)   # high-water mark over all children so far
    rec["rc"] = p.returncode
    for line in log.splitlines():
        if line.startswith("[hierbool] op="):
            for k, v in STAT_RE.findall(line):
                if k in ("variants", "patches", "out_cells", "out_inst", "out_boxes", "flat_equiv_boxes", "J"):
                    rec[k] = float(v) if "." in v else int(v)
    reasons = []
    if p.returncode != 0:
        last = log.strip().splitlines()[-1] if log.strip() else ""
        reasons.append(f"rc={p.returncode}: {last}")
    if max_sec is not None and rec["sec"] > max_sec:
        reasons.append(f"time {rec['sec']} s > {max_sec} s")
    if max_rss is not None and rec["peak_rss_mb"] > max_rss:
        reasons.append(f"peak RSS {rec['peak_rss_mb']} MB > {max_rss} MB")
    rec["status"] = "FAIL" if reasons else "PASS"
    if reasons:
        rec["reason"] = "; ".join(reasons)
    try:
        os.remove(out)
    except OSError:
        pass
    return rec, bool(reasons)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bin", default=os.path.join(SRC, "db", "db_hierbool"))
    ap.add_argument("--out", default="hierbool_bench.jsonl")
    ap.add_argument("--cases")
    ap.add_argument("--max-sec", type=float)
    ap.add_argument("--max-rss-mb", type=float)
    ap.add_argument("--verify", action="store_true", help="also run the per-root flat-vs-hier XOR")
    ap.add_argument("--tmp", default=os.environ.get("TMPDIR", "/tmp"))
    args = ap.parse_args()
    cases = read_cases(args.cases) if args.cases else DEFAULT_CASES
    env = environment(args.bin)
    # ru_maxrss of RUSAGE_CHILDREN is a running maximum, so run each case in its own process
    # tree: re-exec per case keeps the reported peak per case.
    if os.environ.get("_HB_ONE_CASE") is None:
        nfail = 0
        for i, c in enumerate(cases):
            cf = os.path.join(args.tmp, f"hb_case_{os.getpid()}_{i}.txt")
            with open(cf, "w") as f:
                f.write(" ".join(str(x) for x in c[:4]) + (f" {c[4]}" if c[4] is not None else "") +
                        (f" {c[5]}" if c[5] is not None else "") + "\n")
            sub = [sys.executable, os.path.abspath(__file__), "--bin", args.bin, "--out", args.out,
                   "--cases", cf, "--tmp", args.tmp] + (["--verify"] if args.verify else [])
            if args.max_sec is not None:
                sub += ["--max-sec", str(args.max_sec)]
            if args.max_rss_mb is not None:
                sub += ["--max-rss-mb", str(args.max_rss_mb)]
            nfail += subprocess.run(sub, env={**os.environ, "_HB_ONE_CASE": "1"}).returncode
            os.remove(cf)
        print(f"== hierbool bench: {len(cases)} cases, {nfail} failed -> {args.out}")
        return nfail
    nfail = 0
    with open(args.out, "a") as fo:
        for i, c in enumerate(cases):
            rec, bad = run_case(args, env, c, i)
            nfail += bad
            fo.write(json.dumps(rec) + "\n")
            extra = f" ({rec['reason']})" if "reason" in rec else ""
            print(f"{rec['status']:4} {rec['case']:40} {rec.get('sec', '-'):>8} s "
                  f"{rec.get('peak_rss_mb', '-'):>8} MB variants={rec.get('variants', '-')}{extra}")
    return nfail


if __name__ == "__main__":
    sys.exit(main())
