# Davinci against MAGPARSER: the same operations on the same layouts

[Davinci](https://github.com/IHP-GmbH/davinci) (IHP, GPL-3) is a design-rule checker: rule decks
in Python, a C++20 engine over Clipper2, hierarchical ("deep") execution, an OpenCL / CUDA lane for
distance checks, KLayout's semantics. This folder runs one list of 41 layer operations in both
tools on SKY130 layouts, checks that the answers are the same regions, and compares the times.
It is not a whole-deck DRC comparison: Davinci ships decks for IHP SG13G2 and GF180MCU only, and
MAGPARSER has no deck for those.

Measured 2026-12-22. Davinci 1.4.0 at `44d3522`. MAGPARSER: on GB10 the out-of-tree build of
2026-12-21 (`~/tiled_35m_nsys/MAGPARSER_gpu_opt.exe`, the code merged as `165d088`); on x86-64 `a915dc8`
plus the `fix/dimflat-null-b` change. `165d088` was also run on x86-64; the totals of the two
revisions agree within 3%.

## Result

| group | Davinci | MAGPARSER hierarchical | MAGPARSER flat |
|---|---|---|---|
| Booleans (AND, NOT, XOR, OR) | slowest; OR and XOR of routing layers do not finish in 240 to 300 s | 1.1 to 16 times faster than Davinci | 16 to 300 times faster than Davinci |
| sizing | | 3 to 8 times faster | 3.5 to 14 times faster |
| polygon selectors | fastest on GB10 | 3 times slower on GB10, 1.2 to 1.7 times faster on x86-64 | 2 to 13 times slower |
| distance checks (width, space, enclosure) | fastest | 3 to 7 times slower | 16 to 50 times slower, and 41 to 45 GiB on MICROWATT |
| polygon predicates (area, rectangles) | fastest | 8 to 50 times slower | about 100 times slower |

Ranges are over SDT_16 and MICROWATT on both machines, on the operations both tools finished; the
tables are below. The two tools' answers have the same area in all 70 comparisons made (27 on
SDT_16 and 21 on MICROWATT on GB10, 22 on SDT_16 on x86-64).

What this says about MAGPARSER:

1. The Boolean kernel is where it leads, and the flat GPU path leads by far more than the
   hierarchical one: on SDT_16 the 14 Booleans take 2.1 s flat and 39 s hierarchical. On
   SDT_16 and MICROWATT the hierarchical hook costs time instead of saving it.
2. Distance checks, selectors and predicates are the reverse: hierarchical is the faster
   MAGPARSER mode, and Davinci is faster than both. Davinci's one-layer distance checks run on
   the GPU here (its CUDA route was built for the GB10) and take 0.1 to 2.5 s on MICROWATT
   where MAGPARSER takes 1 to 24 s.
3. Flat `DIM_WIDTH` / `DIM_SPACE` / `DIM_ENCLOSURE` and flat `POLY_*` do not scale: on
   MICROWATT (6.4 M polygons of li1) one flat `DIM_WIDTH` takes 111 s on GB10 and 200 s on
   x86-64, and the flat run grew to 41 to 45 GiB in the met1 checks and was stopped.
4. `+` (OR) in hierarchical execution returns boxes that overlap (the sum of the box areas of
   `li1 + met1` on SDT_16 is 1.86 times the area of the region). That is a valid layer for the
   next operation, but it is the cheap half of the work Davinci's `|` does: Davinci has `join`
   for the same thing. The OR rows compare unequal work; AND, NOT and XOR do not have this
   problem.
5. `SIZE` has no hierarchical path. On SDT_16 and MICROWATT it is still 3 to 14 times faster
   than Davinci's `sized`, but on MW4x4 `met1 SIZE 0.1` takes 86 s (Davinci 27 s after its
   layer merge) and `li1 SIZE -0.05` 374 s.

What it says about Davinci:

1. Its union and XOR of dense layers spend their time in Clipper2's hole-ownership pass
   (`Path2ContainsPath1`, 99% of the samples in `met2 | met3` on SDT_16): a mesh with many
   holes is the worst case. The same operations stop at the limit on x86-64, so this is not an
   aarch64 effect.
2. It keeps a 4 x 4 array as cells where it can: `li1 & met1` takes 16 s on MW4x4 and 20 s on
   one MICROWATT. But it merges each layer flat first (met1 of MW4x4: 14.7 M polygons, 207 M
   points, 40 s; all four layers 599 s, 19 GiB), and 8 of 16 MW4x4 operations were stopped by
   the memory limits this shared host forced on the runs (a 24 GiB process cap, or less than
   30 GiB left on the host; the two were not told apart, and a re-check of one distance check
   was stopped at 16 GiB because other jobs had left 11 GiB). MW4x4 therefore says little
   about Davinci's distance checks. Hierarchical MAGPARSER finished all 16 in 960 s at 19 GiB.
3. Its default thread rule counts idle cores, so on a busy machine it runs on one thread. All
   runs here set the thread count.

## The two machines

| | GB10 (spark) | x86-64 (rhel8-A) |
|---|---|---|
| CPU, memory | aarch64, 20 cores, 121 GiB unified with the GPU | 2 x Xeon E5-2680 v3, 24 cores / 48 threads, 125 GiB |
| threads given to both tools | 20 | 24 |
| MAGPARSER | nvfortran 26.1, OpenMP offload to the GB10 GPU | ifx 2025.0, CPU only |
| Davinci | built by hand (`pip install python/` in a venv; `install.sh` refuses aarch64), CUDA route for the GB10 | `install.sh --yes` (micromamba, GCC 15.3), CPU only (`DAVINCI_NVCC=/nonexistent`: the host's old nvcc fails the build) |

Davinci supports x86-64 only. It builds and runs on aarch64, where `long double` (about 560 lines of the
kernel) is software quad precision; that is why the x86-64 host was added. Both machines were
shared with other jobs (load 15 to 40), so single times vary by tens of percent; Davinci's
`met1.sized(0.1)` took 4 to 26 s in some runs and passed the 240 or 300 s limit in others.

## Layouts

| layout | cells | li1 / met1 placed polygons | notes |
|---|---:|---:|---|
| `SDT_16.oas` | 89 | 1.0 M / 0.6 M | 4.5 MB |
| `MICROWATT.oas` | 265 | 6.4 M / 6.3 M | 25 MB |
| `MW4x4.oas` | 266 | 103 M / 101 M | 4 x 4 array of MICROWATT, GB10 only, 16 operations, MAGPARSER hierarchical only (the flat run was stopped twice while loading, by the host's free-memory floor) |

`tiled_35m_pdn_lake.oas` is not in these tables: Davinci's open took 149 s and 33 GiB before it
stopped to ask for a top cell (`Layout(path, "tiled_35m")`). That layout, `MW4x4_FLAT.oas` and
`MW_8x8_5L.oas` are being run with this harness by another session, in
`~/OSS_DOWNLOADS/davinci_cmp/runs/gb10_large/` (its own README).

## Operations and equivalences

`ops.py` holds the list. Spellings (MAGPARSER CTR, Davinci), from `KLAYOUT_OPERATIONS.md`:

| kind | MAGPARSER | Davinci |
|---|---|---|
| Boolean | `a * b`, `a + b`, `a ^ b`, `a @ b` | `a & b`, `a \| b`, `a.xor(b)`, `a - b` |
| sizing | `a SIZE nothing d` | `a.sized(d)` |
| selector | `a POLY_INTERACT b`, `POLY_INSIDE`, `POLY_OUTSIDE` | `a.overlapping(b)`, `a.inside(b)`, `a.not_interacting(b)` |
| distance | `a DIM_WIDTH nothing d`, `DIM_SPACE`, `o DIM_ENCLOSURE i d` | `a.width(d, projection)`, `a.space(d, projection)`, `o.enclosing(i, d, projection)` |
| predicate | `a POLY_AREA nothing lo hi`, `a POLY_RECT nothing` | `a.with_area(lo, hi)`, `a.rectangles()` |

Layers: li1 67/20, met1 68/20, met2 69/20, met3 70/20, mcon 67/44, via 68/44. Distance checks use
the SKY130 values (answer empty on these designs) and three larger ones (answer not empty).

## How it is measured

- MAGPARSER: `decl hierdesign`, default execution (hierarchical where the hook accepts the
  operation; `SIZE` is always flat) and `var execution flat`. Every operation is followed by an
  `ASSERT_ZERO` at level 0, whose timer line carries the run's wall clock; an operation's time is
  the difference of two of these. Load is the clock at the first operation.
- Davinci: wall time of each command (commands run when called). Layers are read first; the
  merge of a layer falls into the first command that uses it.
- An operation that passes the time limit stops the Davinci process; the run starts again
  without it, with the layers merged before the first timed operation (that time is reported
  apart). The sums below take only operations both sides finished, so Davinci's unfinished OR
  and XOR are not in them.
- Areas: a MAGPARSER layer is a set of boxes that may overlap, so the box-area sum of the
  digest is not the region's area. `mp_bench.py --oasout` writes the answers to OASIS and
  `mp_area.py` takes their merged area with Davinci's `area()`; that is compared with the area
  of Davinci's own answer. Distance checks are compared by count only: both tools find none at
  the rule values, and 236,699 / 236,728, 432,888 / 424,351 and 4,184 / 4,184 markers
  (MAGPARSER boxes / Davinci edge pairs) at the larger values on SDT_16. The marker forms
  differ, so these are not expected to be equal.

## Tables

Seconds; a ratio above 1 means MAGPARSER is faster. Per-operation tables are in `results/`
(`f` marks an operation MAGPARSER ran flat, `> N` one stopped at the time limit, `mem` one stopped
at a memory limit). Raw JSON and logs: `~/OSS_DOWNLOADS/davinci_cmp/runs/{gb10,x86}/` on GB10.

### SDT_16, GB10

| MAGPARSER run | group | ops | Davinci, s | MAGPARSER, s | Davinci / MAGPARSER |
|---|---|---:|---:|---:|---:|
| hierarchical | boolean | 14 | 618.9 | 39.1 | 15.81 |
| hierarchical | sizing | 4 | 7.2 | 2.6 | 2.76 |
| hierarchical | selector | 6 | 2.5 | 7.7 | 0.33 |
| hierarchical | distance | 13 | 2.7 | 18.5 | 0.15 |
| hierarchical | predicate | 3 | 0.1 | 3.1 | 0.02 |
| hierarchical | all | 40 | 631.3 | 71.1 | 8.88 |
| hierarchical | finished 41 of 41, peak 0.7 GiB | | | | |
| flat | boolean | 14 | 618.9 | 2.1 | 300.42 |
| flat | sizing | 4 | 7.2 | 1.6 | 4.63 |
| flat | selector | 6 | 2.5 | 9.7 | 0.26 |
| flat | distance | 13 | 2.7 | 47.7 | 0.06 |
| flat | predicate | 3 | 0.1 | 7.9 | 0.01 |
| flat | all | 40 | 631.3 | 69.0 | 9.15 |
| flat | finished 41 of 41, peak 0.7 GiB | | | | |

Davinci: load 0.6 s, layer merge of a restarted run 5.5 s, peak 5.5 GiB; stopped at a limit in 1 of 41 (li1_or_met1).

### MICROWATT, GB10

| MAGPARSER run | group | ops | Davinci, s | MAGPARSER, s | Davinci / MAGPARSER |
|---|---|---:|---:|---:|---:|
| hierarchical | boolean | 9 | 327.5 | 114.7 | 2.85 |
| hierarchical | sizing | 4 | 46.8 | 12.5 | 3.75 |
| hierarchical | selector | 6 | 14.7 | 39.1 | 0.37 |
| hierarchical | distance | 13 | 14.1 | 96.6 | 0.15 |
| hierarchical | predicate | 3 | 0.9 | 17.8 | 0.05 |
| hierarchical | all | 35 | 404.0 | 280.7 | 1.44 |
| hierarchical | finished 41 of 41, peak 1.5 GiB | | | | |
| flat | boolean | 9 | 327.5 | 7.4 | 44.08 |
| flat | sizing | 4 | 46.8 | 13.3 | 3.51 |
| flat | selector | 6 | 14.7 | 173.0 | 0.08 |
| flat | distance | 3 | 5.8 | 253.8 | 0.02 |
| flat | all | 22 | 394.8 | 447.5 | 0.88 |
| flat | finished 28 of 41, peak 44.5 GiB | | | | |

Davinci: load 3.0 s, layer merge of a restarted run 21.9 s, peak 8.0 GiB; stopped at a limit in 6 of 41 (li1_or_met1, li1_xor_met1, met1_or_met2, met1_xor_met2, met2_or_met3, met2_xor_met3).

### MW4x4, GB10 (16 operations, hierarchical MAGPARSER only)

| MAGPARSER run | group | ops | Davinci, s | MAGPARSER, s | Davinci / MAGPARSER |
|---|---|---:|---:|---:|---:|
| hierarchical | boolean | 3 | 143.1 | 100.0 | 1.43 |
| hierarchical | sizing | 1 | 27.2 | 86.0 | 0.32 |
| hierarchical | selector | 2 | 62.7 | 40.9 | 1.53 |
| hierarchical | predicate | 1 | 72.8 | 24.7 | 2.95 |
| hierarchical | all | 7 | 305.9 | 251.6 | 1.22 |
| hierarchical | finished 16 of 16, peak 19.2 GiB | | | | |

Davinci: load 3.3 s, layer merge of a restarted run 598.8 s, peak 20.1 GiB; stopped at a limit in 9 of 16 (met1_xor_met2, li1_shrink_0p05, li1_notinteracting_met1, li1_width_0p17, met1_width_0p14, met1_space_0p14, met1_encl_via_0p055, met1_space_0p20, li1_rectangles).

### SDT_16, x86-64

| MAGPARSER run | group | ops | Davinci, s | MAGPARSER, s | Davinci / MAGPARSER |
|---|---|---:|---:|---:|---:|
| hierarchical | boolean | 10 | 217.3 | 34.4 | 6.32 |
| hierarchical | sizing | 4 | 13.5 | 2.3 | 5.76 |
| hierarchical | selector | 6 | 12.3 | 7.1 | 1.73 |
| hierarchical | distance | 13 | 3.9 | 12.9 | 0.30 |
| hierarchical | predicate | 3 | 0.2 | 2.6 | 0.08 |
| hierarchical | all | 36 | 247.2 | 59.4 | 4.16 |
| hierarchical | finished 41 of 41, peak 1.5 GiB | | | | |
| flat | boolean | 10 | 217.3 | 3.7 | 59.21 |
| flat | sizing | 4 | 13.5 | 1.5 | 8.70 |
| flat | selector | 6 | 12.3 | 25.3 | 0.49 |
| flat | distance | 13 | 3.9 | 121.6 | 0.03 |
| flat | predicate | 3 | 0.2 | 21.5 | 0.01 |
| flat | all | 36 | 247.2 | 173.6 | 1.42 |
| flat | finished 41 of 41, peak 4.6 GiB | | | | |

Davinci: load 1.2 s, layer merge of a restarted run 4.6 s, peak 1.6 GiB; stopped at a limit in 5 of 41 (li1_or_met1, li1_xor_met1, met1_or_met2, met1_xor_met2, met2_or_met3).

### MICROWATT, x86-64

| MAGPARSER run | group | ops | Davinci, s | MAGPARSER, s | Davinci / MAGPARSER |
|---|---|---:|---:|---:|---:|
| hierarchical | boolean | 9 | 232.4 | 206.8 | 1.12 |
| hierarchical | sizing | 4 | 87.7 | 10.6 | 8.29 |
| hierarchical | selector | 6 | 38.7 | 32.9 | 1.18 |
| hierarchical | distance | 13 | 17.0 | 76.2 | 0.22 |
| hierarchical | predicate | 3 | 1.4 | 11.4 | 0.13 |
| hierarchical | all | 35 | 377.2 | 338.0 | 1.12 |
| hierarchical | finished 41 of 41, peak 6.3 GiB | | | | |
| flat | boolean | 9 | 232.4 | 14.6 | 15.91 |
| flat | sizing | 4 | 87.7 | 6.3 | 13.98 |
| flat | selector | 6 | 38.7 | 509.3 | 0.08 |
| flat | distance | 10 | 13.8 | 800.6 | 0.02 |
| flat | all | 29 | 372.6 | 1330.8 | 0.28 |
| flat | finished 35 of 41, peak 41.1 GiB; stopped: stopped at 41.1 GiB resident, 22.1 GiB available | | | | |

Davinci: load 5.0 s, layer merge of a restarted run 20.9 s, peak 8.2 GiB; stopped at a limit in 6 of 41 (li1_or_met1, li1_xor_met1, met1_or_met2, met1_xor_met2, met2_or_met3, met2_xor_met3).

## What was found on the way

- `DimFlat` read `B%n_traps` through a null pointer for one-layer checks: flat `DIM_WIDTH` /
  `DIM_SPACE` ended the ifx build with SIGSEGV. Fixed on branch `fix/dimflat-null-b` (not merged).
- `165d088` did not build with ifx (three standard violations, one missing `-lpthread`);
  `a915dc8` already has those fixes.
- The flat distance checks' memory (above) is the reason two runs on GB10 ended badly: see
  "Incidents".

## Incidents on GB10

Two MAGPARSER runs of this comparison took the shared host to earlyoom's limit before a memory
watchdog was in the runner: the flat MICROWATT pass at 45 GiB (15:40) and a check pass at 8 GiB
while other jobs held the rest (16:00). earlyoom ended both, and at 16:00 it also sent SIGTERM to
a `julia` process of another session (7.7 GiB). Since then `mp_bench.py` and `run_dv.py` stop
their process at `MP_MAX_RSS_GB` / `DV_MAX_RSS_GB` or when the host's available memory falls
under `MIN_AVAIL_GB`.

## Running it

```sh
# one layout through both tools (Davinci, MAGPARSER hierarchical, MAGPARSER flat), then the table
MP=/path/MAGPARSER.exe DVPY=~/OSS_DOWNLOADS/davinci-venv/bin/python NT=20 \
MIN_AVAIL_GB=20 MP_MAX_RSS_GB=30 DV_MAX_RSS_GB=30 DVOPT=--mem=24 \
  ./run_design.sh SDT_16 /path/SDT_16.oas /path/workdir 240 check
DVCMP_OPS=li1_and_met1,met1_space_0p14 ...     # a subset of ops.py
python3 summary.py "label" workdir/dv.json workdir/mp_hier.json workdir/mp_flat.json
```

| file | does |
|---|---|
| `ops.py` | the operation list and both spellings |
| `dv_bench.py`, `run_dv.py` | Davinci run; the same under a time and memory limit per operation |
| `mp_bench.py` | writes the CTR, runs MAGPARSER under the memory watchdog, reads the log |
| `mp_area.py` | merged area of MAGPARSER's answers |
| `compare.py`, `summary.py` | per-operation table; pairwise group sums |
| `run_design.sh` | all of the above for one layout |

Davinci: `~/OSS_DOWNLOADS/davinci` (source) and `~/OSS_DOWNLOADS/davinci-venv` on GB10;
`~/OSS_DOWNLOADS/davinci` and `~/OSS_DOWNLOADS/davinci-env` on rhel8-A.

## Update 2026-12-27 (GB10, MAGPARSER `90f621c` / `2f7aa55`)

Re-measured on GB10 (`spark-bc08`, 20 threads, idle host, `nvfortran` 26.1 + OpenMP GPU offload +
nvCOMP) against Davinci 1.4.0 (`44d3522`) after landing kept merged layers (`flat_kernel`),
parallel OASIS decoding / threaded flatten plan (PRs #17-#23), minimal-promotion datalake
optimizations (`hier-datalake-perf`), and `pnum_cc` GPU `int32` alignment fix (`2f7aa55`).
Per-operation tables: `results/gb10_20261227_*.md`.

| design | matched ops | Davinci (s / peak RAM) | MAGPARSER default (s / peak RAM) | Davinci / MAGPARSER | areas |
|---|---:|---:|---:|---:|---|
| `SDT_16` (live idle back-to-back subset) | 15 | 197.6 s / 5.4 GiB | 0.4 s / 0.6 GiB | **534.2x** (688.5x Booleans, 80.4x sizing, 96.7x selectors, 19.9x distance, 8.1x predicates) | — |
| `SDT_16` (all 41 ops; 1 DV timeout >240 s) | 40 | 631.3 s / 5.5 GiB | 0.6 s / 0.6 GiB (`--flat` GPU: 4.4 s / 1.0 GiB) | **1,018.3x** (1,345.4x Booleans; flat GPU 142.8x overall, 370.6x Booleans) | 27/27 equal |
| `MICROWATT` (all 41 ops; 6 DV timeouts >300 s) | 35 | 404.0 s / 8.0 GiB | 2.2 s / 2.1 GiB (all 41/41: 5.0 s wall) | **182.0x** (218.3x Booleans, 275.4x sizing, 122.1x selectors, 36.2x distance, 23.4x predicates) | 21/21 equal |
| `MW4x4` (all 16 ops; 9 DV timeout/OOM) | 7 | 305.9 s (+598.8 s merge) / 20.1 GiB | 13.1 s / 17.8 GiB (all 16/16: 106.1 s wall) | **23.4x** on 7 ops (>132x `met1_xor_met2`, 316.6x `met1_area_lt_0p083`) | — |
