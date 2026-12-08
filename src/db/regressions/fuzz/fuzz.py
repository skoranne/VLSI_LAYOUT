#!/usr/bin/env python3
"""Mutation fuzzer for the layout DB readers (regressions/fuzz/run_fuzz.sh).

usage: fuzz.py HARNESS SEEDDIR WORKDIR SEED ITERATIONS [TIMEOUT_S]

Takes the .oas/.gds files in SEEDDIR, applies 1-6 random byte mutations (OASIS magic kept),
runs `HARNESS file mode` for a random mode and classifies the outcome. A sanitizer report,
std::terminate, a signal or an exit status other than 0/1/3, or a timeout is a finding: the
input is saved to WORKDIR/crash/ and the script exits 1. Deterministic for a given SEED.
"""
import collections
import glob
import os
import random
import subprocess
import sys


def main():
    harness, seeddir, work, seed, iters = sys.argv[1:6]
    timeout = float(sys.argv[6]) if len(sys.argv) > 6 else 10.0
    rng = random.Random(int(seed))
    seeds = sorted(glob.glob(os.path.join(seeddir, "*.oas")) + glob.glob(os.path.join(seeddir, "*.gds")))
    seeds = [open(f, "rb").read() for f in seeds]
    seeds = [d for d in seeds if 0 < len(d) <= 2 << 20]
    if not seeds:
        print("fuzz: no seed files in", seeddir)
        return 2
    env = dict(os.environ,
               # detect_stack_use_after_return=0: ASan's fake stack makes deep hierarchy walks
               # ~300x slower (50 us per placement) and turns valid DAG inputs into timeouts
               ASAN_OPTIONS="hard_rss_limit_mb=1500:detect_leaks=0:allocator_may_return_null=1:abort_on_error=0"
                            ":detect_stack_use_after_return=0",
               UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=0",
               LDB_FUZZ_CAP="200000")
    os.makedirs(os.path.join(work, "crash"), exist_ok=True)
    seen = collections.Counter()
    outcomes = collections.Counter()
    fn = os.path.join(work, "fz_%s.bin" % seed)
    for it in range(int(iters)):
        d = bytearray(rng.choice(seeds))
        for _ in range(rng.randint(1, 6)):
            k = rng.randrange(13 if d[:5] == b"%SEMI" else 0, len(d))
            r = rng.random()
            if r < 0.6:
                d[k] = rng.randrange(256)
            elif r < 0.8:
                d[k] ^= 1 << rng.randrange(8)
            else:
                d[k:k] = bytes([rng.choice([0x80, 0xff, 0x7f, 0])])
        with open(fn, "wb") as fh:
            fh.write(d)
        mode = rng.choice(["0", "1", "2", "3", "4", "5", "6", "7", "8", "10"])
        sig = None
        try:
            p = subprocess.run([harness, fn, mode], env=env, capture_output=True, timeout=timeout)
            out = (p.stdout + p.stderr).decode(errors="replace")
            for line in out.splitlines():
                if "ERROR: AddressSanitizer" in line or "runtime error" in line or "terminate called" in line \
                        or "ERROR: LeakSanitizer" in line:
                    sig = line.split("/")[-1][:140] if "runtime error" in line else line[:140]
                    break
            if sig is None and p.returncode not in (0, 1, 3):
                sig = "rc=%d" % p.returncode
            outcomes[p.returncode] += 1
        except subprocess.TimeoutExpired:
            sig = "TIMEOUT"
        if sig:
            if seen[sig] == 0:
                keep = os.path.join(work, "crash", "%s_%d_m%s.bin" % (seed, it, mode))
                with open(keep, "wb") as fh:
                    fh.write(d)
                print("FINDING it=%d mode=%s %s -> %s" % (it, mode, sig, keep), flush=True)
            seen[sig] += 1
    try:
        os.unlink(fn)
    except OSError:
        pass
    print("fuzz seed=%s iterations=%s outcomes(rc:count)=%s findings=%s" % (seed, iters, dict(outcomes), dict(seen)))
    return 1 if seen else 0


if __name__ == "__main__":
    sys.exit(main())
