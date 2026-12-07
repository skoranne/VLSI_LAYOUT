#!/usr/bin/env python3
"""Unit test of regress.py (review W5): digests keyed by occurrence, XFAIL accounting, --strict.

usage: test_regress_py.py   (exit 0 = pass)
"""
import importlib.util
import os
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("regress", HERE.parent.parent / "regress.py")
R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)
fails = 0


def check(cond, msg):
    global fails
    print(("PASS " if cond else "FAIL ") + msg)
    fails += 0 if cond else 1


def dg(line, layer, n, area=10, h=1):
    return dict(line=line, layer=layer, n=n, area=area, hsum=h, hxor=h)


# 1. a CTR line that produces the same layer twice (loop / macro): both occurrences compared
a = [dg(5, "m:x", 1), dg(5, "m:x", 2)]
b = [dg(5, "m:x", 1), dg(5, "m:x", 3)]
mm = R.compare_digests(a, b)
check(len(mm) == 1 and "#2" in mm[0], "second occurrence of (line 5, m:x) differs -> 1 mismatch (%s)" % mm)
check(R.compare_digests(a, a) == [], "identical lists -> no mismatch")
check(len(R.compare_digests(a, a[:1])) == 1, "missing second occurrence is reported")
ca, cb, n = R.common_prefix(a, a[:1])
check(n == 1 and len(ca) == 1 and len(cb) == 1, "common prefix keeps (line, layer, occurrence)")

# 2. KNOWN_FAILURES -> XFAIL, not counted
check({"ovlp_sq_gds", "hier_ovlp", "hier_fft16"} <= set(R.KNOWN_FAILURES), "known failures listed")
check(R.tag(dict(name="hier_ovlp", ok=False)) == "XFAIL" and R.tag(dict(name="x", ok=False)) == "FAIL"
      and R.tag(dict(name="hier_ovlp", ok=True)) == "PASS", "tag(): PASS/FAIL/XFAIL")

# 3. --strict: a missing OASIS corpus file fails the case; without it the file is skipped
with tempfile.TemporaryDirectory() as d:
    spec_ = {"files": [Path(d) / "does_not_exist.oas"]}
    r1 = R.run_oasis_case("x", spec_, Path(d), Path(d), dict(os.environ), 10, ["default"], strict=False)
    r2 = R.run_oasis_case("x", spec_, Path(d), Path(d), dict(os.environ), 10, ["default"], strict=True)
    check(r1["ok"] and not r2["ok"], "--strict turns a missing input into a failure")

print("test_regress_py: %d failure(s)" % fails)
sys.exit(fails)
