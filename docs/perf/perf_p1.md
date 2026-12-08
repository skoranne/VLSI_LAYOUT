# perf_p1: snap rounding (SR) on the GPU — identical-edge merge on the device

Agent P1 ("gpusr"), branch `perf/p1_gpusr` (from `perf/engine-performance` @ 7962342).
Machine: aarch64 GB10, 20 Grace cores + Blackwell GPU, 121 GB unified memory, shared with
four other perf agents and other users. **Load average during the measurements was 53-210
(median ~90-140)**, so every absolute time below is inflated and noisy; the conclusions rest on
interleaved runs, medians and in-process A/B timings.

## 1. What was there, what was slow (measured)

The SR stages named in the plan (cell registration count/fill, crossing pair tests per cell,
hot-pixel tests, hits, fragments, identical-fragment merge) were **already on the device**:
`snap_gpu_chain` (commit 5bbb9d4, `MAGPARSER_TRAP_GPU`, `MAGPARSER_TRAP_GPU_CHECK`). Profiling
the existing GPU path (`MAGPARSER_TRAP_GPU_PROFILE=1`, SDT16S_R030 66/44+67/44, 18.2 M edges):

| SR stage (existing GPU path) | time (s) |
|---|---|
| **identical-edge merge `ident_reps` (CPU: hash, Thrust sort, serial `run_starts`, groups)** | **0.29-0.88** |
| **compaction of the merged edges (`TrapSnapRound`, three serial loops over n)** | **0.15-0.37** |
| chain H2D of the merged edges | 0.06-0.08 |
| grid + cross + hot + hits + frag (device chain) | 0.36-0.60 |

The **host identical-edge merge plus compaction was the largest remaining SR stage**, as large
as the whole device chain. It is not reported in any `t_*` field (it ran before `snap_core`),
which is why it was invisible in TRAPBOOL/MAGPARSER phase tables. The second finding: the
default GPU threshold (`MAGPARSER_TRAP_GPU_MIN` = 2 M edges) kept mid-size inputs (0.5-2 M edges)
on the CPU, where the GPU chain is already 2-8x faster (table 3).

## 2. What changed (src/trap_merge.f90 unless noted)

* `ident_compact_gpu` / `ident_compact_dev` (new): the identical-edge merge **and** the
  compaction on the device. Hash of the four coordinates (any fixed hash: the result is defined
  by exact equality), stable CUB radix sort of (key, index), runs (`trap_gpu_runs`), then per
  run each segment takes the first earlier segment of its run with the same coordinates (= the
  smallest index of its group because the sort is stable; O(run) for identical copies,
  O(run^2) only on hash collisions); keep flags, exclusive scan, scatter of the survivors and
  atomic integer winding sums (order-independent, so deterministic). The merged edge set stays
  **device resident**: its host arrays are allocated but never written, and `snap_gpu_chain`
  consumes the mapping in place (its `target enter data map(to:)` finds the data present, so no
  H2D; its exit is now `map(release:)` instead of `delete`).
* `TrapSnapRound`: in GPU mode (`trap_gpu_mode == 1`) runs the device-resident path; on any
  device failure falls back to the host path. On a chain failure in device-resident mode the
  merged edges are copied home (`dev_home5`) and the CPU path runs on them. Host path:
  `TrapIdentReps` + compaction, now parallel (`keep_positions` blocked prefix sum, atomic
  integer winding sums) instead of three serial loops.
* `TrapIdentReps` (public): dispatcher CPU / GPU (`ident_reps_gpu`) / check mode
  (`MAGPARSER_TRAP_GPU_CHECK=1` runs both and prints `TRAP_GPU_CHECK ident: PASS|FAIL`, FAIL is
  an anomaly).
* `snap_core` takes the GPU mode decided once in `TrapSnapRound` (on the pre-merge edge count),
  an optional bounding box and the device-resident flag.
* Memory: `sr_gpu_fits` refuses the device path (CPU fallback, rc 99) when the transient need
  (~104 B/edge for the merge, peak) exceeds `MAGPARSER_GPU_MEM_BUDGET` (GB, when set) or 90%
  of the free device memory. Transient arrays are freed before the chain starts; only the
  merged edges (40 B/edge) stay mapped during the chain (the chain no longer needs its own copy).
* Default `MAGPARSER_TRAP_GPU_MIN` 2 000 000 -> **500 000** edges (table 3; the variable still
  overrides). New switch `MAGPARSER_TRAP_GPU_IDENT=0`: keep the merge on the host in GPU mode
  (the pre-P1 behaviour; used for the A/B below).
* Profiling: `MAGPARSER_TRAP_GPU_PROFILE=1` now also prints `TRAP_PROFILE ident_reps` /
  `ident_compact_gpu` and the `TRAP_GPU ident:` kernel split.
* `src/test_trapsr_gpu.f90` (new), `src/Makefile.nvf` (rule + `CHECK_UNIT_EXTRA`),
  `src/DEPENDENCIES.txt` (edge). No changes to wide_int.f90 / exact_predicates.f90 were needed
  (the predicates were already `declare target`).

## 3. Results

### 3.1 In-process A/B of TrapSnapRound (test_trapsr_gpu.exe bench, median of 5, interleaved)

Random short segments (extent <= 400 dbu, constant density), 20 threads, load 136-145.
`cpu` = `cpu_only`; `gpu_hostident` = GPU chain with the host merge (pre-P1 GPU path, with the
new parallel host compaction); `gpu` = new device-resident path. Fragments compared equal on
every rep.

| edges | dup frac | cpu (s) | gpu_hostident (s) | gpu new (s) | new vs hostident | new vs cpu |
|---|---|---|---|---|---|---|
| 250 k | 0.001 | 0.128 | 0.074 | 0.039 | 1.9x | 3.3x |
| 500 k | 0.001 | 0.061 | 0.014 | 0.011 | 1.3x | 5.6x |
| 1 M | 0.001 | 0.391 | 0.188 | 0.150 | 1.3x | 2.6x |
| 2 M | 0.001 | 0.549 | 0.189 | 0.075 | 2.5x | 7.3x |
| 7 M | 0.001 | 1.798 | 0.496 | 0.279 | 1.8x | 6.4x |
| 18 M | 0.001 | 4.246 | 0.987 | 0.527 | 1.9x | 8.1x |
| 250 k | 0.2 | 0.118 | 0.012 | 0.042 | 0.3x | 2.8x |
| 500 k | 0.2 | 0.040 | 0.016 | 0.009 | 1.9x | 4.6x |
| 1 M | 0.2 | 0.084 | 0.035 | 0.016 | 2.2x | 5.4x |
| 2 M | 0.2 | 0.216 | 0.078 | 0.039 | 2.0x | 5.5x |
| 7 M | 0.2 | 0.746 | 0.310 | 0.121 | 2.6x | 6.2x |
| 18 M | 0.2 | 2.476 | 1.131 | 0.553 | 2.0x | 4.5x |

Growth 1 M -> 18 M (dup 0.2): new GPU 34x for 18x the edges (cpu 29x, hostident 32x): linear
within noise. At 250 k the device path is not reliably faster than the host merge (launch and
CUB temp-allocation latency dominate), so the 500 k default threshold keeps such inputs on the
CPU unless `MAGPARSER_TRAP_GPU=1` is set.

### 3.2 Real data, merge stage only (TRAPBOOL, MAGPARSER_TRAP_GPU=1, PROFILE, 3 interleaved runs)

SDT16S_R030 66/44+67/44 (18.18 M edges, 3.52 M duplicates):

| | run 1 | run 2 | run 3 |
|---|---|---|---|
| host merge + compaction (`MAGPARSER_TRAP_GPU_IDENT=0`) + chain H2D | 0.827 + 0.079 | 0.998 + 0.078 | 1.254 + 0.081 |
| device merge + compaction (new) + chain H2D | 0.563 + 0.025 | 0.413 + 0.022 | 0.464 + 0.018 |

Both include the one-time CUDA context set-up of the process (~0.2-0.3 s here; the host path
pays it in the first Thrust sort). Kernel split of the new path on SDT16S_R030 66/20+65/20
(6.72 M edges): H2D 0.035, hash+sort+runs 0.035, reps+scan 0.004, compaction 0.013, total
0.087 s; the chain's H2D drops from 0.036 to 0.009 s.

### 3.3 End to end (TRAPBOOL -ops AND, base vs new, medians of 4, interleaved, load 53-112)

`SR` = t_total - t_edges - t_sweep - t_stitch (includes the merge, which no t_* field shows).

| input (edges) | path | SR base | SR new | t_total base | t_total new | wall base | wall new | peak RSS base/new (MB) |
|---|---|---|---|---|---|---|---|---|
| SDT16S_R030 window 1/4, 66/20+65/20 (1.71 M) | GPU (forced) | 0.831 | 0.503 | 2.790 | 2.422 | 5.12 | 4.75 | 848/844 |
| same | CPU | 1.028 | 1.080 | 2.580 | 3.051 | 5.16 | 5.08 | 867/868 |
| SDT16S_R030 66/20+65/20 (6.72 M) | GPU | 1.252 | 1.258 | 7.688 | 7.008 | 10.76 | 10.65 | 1990/1991 |
| same | CPU | 2.890 | 3.449 | 9.273 | 9.810 | 13.33 | 13.23 | 2194/2096 |
| SDT16S_R030 66/44+67/44 (18.18 M) | GPU | 2.091 | 1.344 | 9.761 | 8.209 | 12.89 | 12.11 | 2308/1907 |
| same | CPU | 3.621 | 4.243 | 10.073 | 11.177 | 13.49 | 15.17 | 3001/3298 |

A second interleaved set (3 runs, load 132-156, adds a 0.79 M-edge window) gave GPU SR
base/new 1.18/0.77 s (0.79 M), 0.83/1.00 (1.71 M), 1.52/2.03 (6.72 M), 2.78/2.05 (18.2 M):
at this load the end-to-end SR numbers move by +-40% between sets (the CPU rows, whose code
path changed only in the compaction, moved by the same amount), so the in-process tables 3.1 and
3.2 are the reliable measure. The sweep (`t_sweep`, CPU, P2's area) is 60-75% of t_total and
dominates the end-to-end time; SR on the GPU is now 10-15% of a single-op Boolean.

Default dispatch change: an input of 0.5-2 M edges (e.g. the 0.79 M / 1.71 M windows) now takes
the GPU chain by default; SR there is 1.5-2x faster than the CPU path (rows "GPU (forced)" vs
"CPU" above, table 3.1).

### 3.4 MAGPARSER end to end (any-angle AND + XOR, `var anyangle 1`, 3 interleaved runs, load 155-255)

| input | base wall (s) | new wall (s) | median base / new | peak RSS base/new (MB) | LAYER_DIGEST |
|---|---|---|---|---|---|
| SDT16S_R030 66/20, 65/20 centre window 1/16 (0.79 M edges) | 5.8, 5.7, 5.6 | 4.7, 6.2, 5.0 | 5.69 / 4.96 | 774/804 | identical (all 6 runs) |
| SDT16S_R030 66/20, 65/20 full (6.72 M edges) | 70.1, 73.6, 78.7 | 66.5, 86.3, 67.5 | 73.6 / 67.5 | 5276/5561 | identical (all 6 runs) |

The 0.79 M-edge window now takes the GPU snap rounding by default (threshold 500 k). The
full-design run is dominated by loading, the sweep and the output store; one new run (86 s)
coincided with the load peak (255).

### 3.5 Memory

Host peak RSS on the GPU path drops on duplicate-heavy inputs (18.2 M edges: 2308 -> 1907 MB):
the merged edge set's host arrays are never touched. Device: the merge needs ~104 B/edge
transient (1.9 GB at 18 M edges, checked against `MAGPARSER_GPU_MEM_BUDGET`); afterwards only
the merged edges (40 B/edge) stay mapped, and the chain no longer allocates its own copy.

## 4. Correctness evidence

* `test_trapsr_gpu.exe` (new, in `make check` via `CHECK_UNIT_EXTRA`): 20 random cases (100 to
  200 k edges, dense 12x12 grids to sparse, up to 98% duplicates, windings cancelling to 0,
  horizontals, shared endpoints): `TrapIdentReps` device == host element by element and in
  check mode; `TrapSnapRound` device-resident path == `cpu_only` fragment by fragment (exact
  order), plain and banded (seam + row window); `MAGPARSER_TRAP_GPU_CHECK=1` no anomaly. PASS
  under `OMP_TARGET_OFFLOAD=MANDATORY` at OMP_NUM_THREADS=1 and 20. The bench mode also compares
  all three paths on 250 k-18 M edges (all equal).
* TRAPBOOL output **bit-identical to the baseline binary** (`cmp` of the OASIS files, ops
  AND,NOT,XOR) on SDT16S_R030 66/20+65/20 and 66/44+67/44, both with the GPU path and with
  `MAGPARSER_TRAP_GPU=0`; all bench runs report identical area2 base vs new.
* `MAGPARSER_TRAP_GPU_CHECK=1` (final binary) on SDT16S_R030 66/44+67/44 (18 M edges): `TRAP_GPU_CHECK ident:
  PASS` and `TRAP_GPU_CHECK: PASS grid=ok cross=ok hot=ok hits=ok frag=ok`.
* Rational gold check: **12/12** (default dispatch) and **12/12** with `MAGPARSER_TRAP_GPU=1`.
* RICTCMP on the 0.79 M-edge window, ops OR,AND,NOT,XOR,BNOTA: `equal=T` x5 with GPU and with
  CPU SR, digests identical to the baseline binary.
* test_trapmerge / test_trapbool / test_trapscan PASS at OMP_NUM_THREADS=1 and 20.
* Quick tier (`--modes cpu,gpu`): `regress.py compare` base vs new: **0 cases differ**
  (57 PASS, 6 known XFAIL, 1 FAIL in both: `snapround_quick` needs TRAPFIG.exe, which the
  harness does not build; run separately with TRAPFIG built: 323/323 pass with
  `MAGPARSER_TRAP_GPU=0` and `=1`).
* `make -f Makefile.nvf check` (final build): check-deps 0 missing, check-unit 0 failures
  (includes test_trapsr_gpu), check-db fuzz 0 failures, check-review w1-w5 0 failures.
* `python3 tools/check_deps.py .`: 0 missing edges.

## 5. Risks

* nvfortran target-region codegen: the merge kernels use only unconditional stores or the
  verified `if (...) cycle; store` form, `iand`/`ieor`/integer division (no `shiftl/shiftr`), an
  `exit` in an inner loop, and an int64 `atomic update`; all are covered by the equality test.
* The device-resident path relies on OpenMP present-table semantics: the chain's
  `map(to:)` on already-mapped arrays must not copy, and its exit is now `release`. If a
  future caller maps the chain inputs with a different extent, the chain would copy stale host
  data; `snap_core(dev=.true.)` is only called from `TrapSnapRound`.
* Lower default threshold (500 k): more mid-size snaps go to the device; device failure still
  falls back to the CPU path, and `MAGPARSER_TRAP_GPU_MIN` restores the old value.
* Device memory is checked against the budget for the merge only; the chain itself (unchanged)
  still does not consult `MAGPARSER_GPU_MEM_BUDGET`.

## 6. What is left

* The sweep (`TrapSweepUnion`/`TrapSweepMulti`, CPU) is now 60-75% of a Boolean; it is the
  next target (G2 in ANYANGLE_PLAN.md, outside P1's files).
* `TrapBuildEdges` (t_edges 0.1-0.4 s at 7-18 M edges) is CPU only.
* Inside host parallel regions (per-band snaps of repl_trap) the GPU is still skipped unless
  `MAGPARSER_TRAP_GPU=1`; batching many small band snaps into one device call would be needed.
* One-time CUDA context set-up (0.2-0.8 s under load) is paid by the first SR of a TRAPBOOL
  run; MAGPARSER pays it once per process.
