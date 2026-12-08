# P6 "hotpath": ifx polymorphism / allocatable-copy / per-iteration overhead audit

Branch `perf/p6_hotpath` (from `perf/engine-performance` @ 7962342). Agent P6.

## 1. The audit tool: `src/tools/hotpath_audit.py`, `make check-hotpath`

`tools/hotpath_audit.py [SRC] [--all] [--min-score=N] [--tsv] [--strict] [--depth=N] [file.f90 ...]`
scans every `!$omp parallel|do|loop|taskloop|target` compute region of `src/*.f90` (the lexical
body, plus the procedures called from it, two levels deep) and reports:

| category | what |
|---|---|
| `CLASS` | call of a procedure with a `class(...)` dummy |
| `TBP` | type-bound procedure call `x%p(...)` or type-bound operator (`box1 == box2`), even on a concrete type |
| `ACOPY` | intrinsic assignment of a derived type with allocatable components (types resolved through each file's `use` graph; `=>` excluded) |
| `AFUNC` / `ARES` | function result of such a derived type / any allocatable result |
| `ALLOC` | allocate/deallocate/move_alloc per iteration; `ALLOC1` once per thread, `GROW` amortised capacity growth (low score) |
| `GETENV` | `get_environment_variable` in the region |
| `FSHARE` | per-iteration write to a per-thread slot of a shared array (`x(tid) = ..`, `x(tid)%n = ..`, `call push(x(tid), ..)`): neighbouring threads' slots share cache lines. `FSHARE1` = once per thread |
| `c:<cat>` | the same, found in a callee (`via a>b -> file:line`) |

Findings are scored by area hotness (Boolean 10, PNum 9, merge/FASCL/topo 8, trap/engine 7,
compact 6, other 3, tests/viewer 0, +1 for hot routine names, +1 for the ifx-specific categories,
-4 for once-per-thread / growth). A line (or region directive) with `! hotpath-ok` is exempt.

`make -f Makefile.<x> check-hotpath` (in `check.mk`, also part of `check` and `check-nodata`)
prints the findings with score >= `HOTPATH_MIN_SCORE` (default 8) and never fails; `--strict` turns
the count into the exit status for a gating CI job.

## 2. Audit result (score >= 5, before = 7962342, after = this branch)

```
before: 129 findings (ACOPY=2 AFUNC=4 ALLOC=17 ALLOC1=8 ARES=1 CLASS=2 FSHARE=18 c:ACOPY=3 c:ALLOC=40 c:GETENV=3 c:GROW=16 c:TBP=15)
after : 108 findings (ACOPY=2 AFUNC=4 ALLOC=17 ALLOC1=8 ARES=1 CLASS=2 FSHARE=3  c:ACOPY=3 c:ALLOC=37 c:GETENV=3 c:GROW=18 c:TBP=1 c:FSHARE1=9)
```

The previous ifx clean-ups (55b8c2f / 7138cb2: POD FASCL evaluator, concrete codec init, no
class(...) in Boolean/PNumLoop) hold: no `CLASS`/`TBP` call is left in the lexical body of any
Boolean, PNum, FASCL or topo region. What the audit found instead, ranked:

| score | area | finding | status |
|---|---|---|---|
| 11 | PNum | `pnummerge.f90` PerformMerge / PerformMergeWithOverlapDetection: `overlap_areas(tid) += ..` (adjacent 8-byte reals), `push_edge(buffers(tid))`, `push_int(area_buffers(tid))` per overlapping pair | **fixed** |
| 9 | topo | `trap_topo.f90` contact_pairs: `TBF(tid)%n`, `TBF(tid)%a(..)` per contact | **fixed** |
| 8 | trap/topo | `trap_pnum.f90` TrapPNum contacts `pb_push(pb(tid))`, poly_props `stab_add(TT(tid))` | **fixed** |
| 7 | topo | `trap_topo.f90` TrapTopoPieceCover: 12 allocate/deallocate per piece (+2 per sort_by_key) | **fixed** |
| 6 | compact | `box_codec.f90` CompressBoxesUsingCodec / DecompressBoxesUsingCodec: `get_w_index`, `add_w`, `get_h_index`, `add_h` type-bound, `class(BoxCodec)` dummies, per box | **fixed** (file outside P6's list, minimal change) |
| 9 | engine | `design_impl.f90` CalculateFrameNotTask `grids(rows,cols) = Box` (Layer copy) | left: once per grid cell (K_GRID**2 cells), not per box |
| 8 | engine | `band_exec.f90` `cp = part_of(..)` returns `type(CompactLayer)` per window/cell | P2's file, listed below |
| 8 | trap | `trap_merge.f90` snap_core `buf_push(tb(tid), ..)` per item | P1's file, listed below |
| 8 | trap | `trap_compact.f90` TrapColdEncode/Decode allocate per chunk | per chunk (not per trapezoid); unowned |
| 8 | FASCL | `fascl.f90` ext_to_prop / ext_fassign copy `PropValue`/`PropField` | only for STRING/STRUCT results (the POD FastVal path has none); see section 5 |
| 7 | compact | `compressed_spatial_index.f90` `decode_chunk` / `compress_chunks_worker` have `class(CompressedSpatialIndex)` dummies | per chunk; unowned |
| 7 | engine | `design.f90` PreprocessLayer `get_environment_variable` per grid cell (FrameNot, frame functions) | P2's file, per cell |
| 7 | trap | `trap_dedup.f90` cover_entry allocates per entry | unowned |

Full TSVs: `tools/hotpath_audit.py . --tsv` (before: run it on a `git archive 7962342`).

## 3. What changed (file:routine)

* `pnummerge.f90` PerformMerge, PerformMergeWithOverlapDetection: the CPU pair search runs in
  outlined workers `merge_edges_worker` / `overlap_edges_worker` (orphaned `!$omp do`, same
  schedules). The thread's EdgeBuffer/IntBuffer are `move_alloc`-ed into locals, the overlap
  sums accumulate in local reals, everything is handed back once per thread. Same additions in
  the same order per thread: sums and edge lists are bit-identical for a given partition.
* `trap_pnum.f90` TrapPNum: contact search in `contacts_worker` with a thread-local PairBuf;
  poly_props in `poly_props_worker` with a thread-local SlopeTab (was `TT(tid)` of a shared
  array). Union-find by smaller root and exact per-slope sums are order-free.
* `trap_topo.f90` coverage: `coverage_worker` keeps one grow-only `CoverWork` scratch per thread
  and calls `piece_cover(.., ws)`; `sort_by_key` takes the scratch; `TrapTopoPieceCover` keeps its
  public interface (wrapper with a local CoverWork; used by test_traptopo and the hook iface).
  contact_pairs collects pairs in private arrays, moved to `TBF(tid)` once.
* `box_codec.f90`: `codec_get_w_index_c`, `codec_get_h_index_c`, `codec_add_w_c`, `codec_add_h_c`
  with `type(BoxCodec)` dummies, called directly from the per-box loops; the type-bound names are
  thin `select type` wrappers.

No new `use` edges (`check_deps.py`: 0 missing). No interface change outside the modules.

## 4. Measurements

Benchmarks (inputs outside the repo, CTRs in the job scratch):
* `manh.ctr`: SDT16S_R000.oas (Manhattan, 8M boxes): AND/OR/NOT/XOR, INTERACT/INSIDE/OUTSIDE/TOUCH,
  GROW, SIZE, three FASCL lambdas (PNUM, AREA+STRING, WHEN).
* `topo_aa.ctr`: synthetic any-angle layout (90k rotated quads on 1/0, 270k on 2/0; KLayout
  generator `gen_aa.py`), `var anyangle 1`, INTERACT / INSIDE / OUTSIDE / COVERS / NOT_INSIDE.
* `bench_p6_codec.f90`: CompressBoxesToStream + DecompressStreamToBoxes on 4M boxes (best of 3).
* `fascl.ctr` (ifx only): four FASCL lambdas on SDT16S_R000 68/20 and 67/20.

Medians of 3, interleaved base/new. Phase times from `MAGPARSER_PHASE_TIMERS=1` and the
`anyangle topo` INFO lines (sums over the ops of the CTR).

### ifx 2025.0, rhel8-A (48 CPUs, load average 40-94 during the runs)

| case | metric | threads | base | new | new/base |
|---|---|---|---|---|---|
| codec | compress (s) | 1 | 0.237 | 0.228 | 0.96 |
| codec | compress (s) | 48 | 0.057 | 0.041 | **0.72** |
| codec | decompress (s) | 1 | 0.095 | 0.095 | 1.00 |
| codec | decompress (s) | 48 | 0.034 | 0.039 | 1.16 |
| manh | pnum.edges_cpu (s) | 1 | 9.41 | 9.89 | 1.05 |
| manh | pnum.edges_cpu (s) | 48 | 1.47 | 1.12 | **0.76** |
| manh | pre.pnum (s) | 48 | 2.10 | 2.07 | 0.98 |
| manh | not.cpu (s) | 48 | 0.61 | 0.51 | 0.84 (untouched code: noise level) |
| manh | wall (s) | 1 / 48 | 49.4 / 26.1 | 50.3 / 25.0 | 1.02 / 0.96 |
| topo_aa | t_cover (s) | 1 | 27.2 | 26.4 | 0.97 |
| topo_aa | t_cover (s) | 48 | 1.46 | 1.36 | 0.93 |
| topo_aa | t_pairs (s) | 1 / 48 | 17.6 / 3.24 | 18.5 / 3.44 | 1.05 / 1.06 |
| topo_aa | t_pnum (s) | 1 / 48 | 33.7 / 15.1 | 33.8 / 14.4 | 1.00 / 0.96 |
| topo_aa | wall (s) | 1 / 48 | 91.0 / 30.8 | 93.1 / 29.9 | 1.02 / 0.97 |
| fascl | FASCL cpu (s) | 1 / 48 | 0.47 / 8.5 | 0.50 / 10.0 | (code unchanged) |
| all | max RSS | | | | 0.99-1.04 |

### nvfortran 26.1, GB10 (20 CPUs, load average 180-210 during the runs: not usable for speed)

The local machine was oversubscribed ~10x by other jobs while the A/B ran; phases whose code did
not change moved by 0.33x-1.5x between interleaved runs, so these numbers only show that nothing
regressed beyond the noise. t=1 medians (new/base): pnum.edges_cpu 0.62, t_cover 0.51, t_pnum
0.52, wall 0.52 (manh) / 0.71 (topo); t=20: pnum.edges_cpu 1.41, t_cover 1.26, wall 1.54 / 1.12,
with untouched phases (or.via_not 0.33 at t=1) showing the same spread. Memory: RSS unchanged
(manh 419/588 MB, topo_aa 359->347 / 389->357 MB at t=1/20).

`test_traptopo` timing (old reference / new, one piece vs many candidates; t=1, loaded host):
grid nc=2500 0.0063 s / 0.0023 s, strips nc=1400 7.26 s / 0.32 s (the slab sweep, unchanged here).

### Reading

The ifx 48-thread runs show what the changes target: the PNum pair search (`pnum.edges_cpu`,
false sharing on `overlap_areas(tid)` and the buffer counters) -24%, the snappy spill codec
(type-bound dictionary calls per box) -28% on compress; the any-angle coverage test -7%.
Single-thread times are unchanged (as expected: the fixes remove inter-thread interference and
per-call allocation, not arithmetic). Whole-CTR wall time moves 3-4%, inside the noise of a
host at load 40-94. The large 5x-600x ifx effects named in AGENTS.md were already removed by
55b8c2f / 7138cb2; the audit found no remaining `class(...)`/type-bound call in a Boolean, PNum,
FASCL or topo loop.

## 5. Correctness

* Quick tier, cpu+gpu: branch run 58 PASS, 0 FAIL, 6 XFAIL (known); `regress.py compare
  q_base/results.json q_new/results.json` -> `0 case(s) differ/regress` (and 0 for the separately
  run snapround_quick / persian_quick baselines). Baseline run: 56 PASS, 6 XFAIL (known), and
  `snapround_quick` / `persian_quick` (need TRAPFIG.exe / RICTCMP.exe, built afterwards and run
  separately for both: PASS). GPU-mode `topo_batch_019` / `topo_extra_002` crashed once in the
  first baseline run (CUDA "Failing in Thread:1", shared GPU) and passed on rerun: flaky host,
  unrelated.
* Benchmark digests (`MAGPARSER_LAYER_DIGEST=1`): every op output identical between base and new,
  at every thread count, on both nvfortran and ifx (manh 12/12 and topo_aa 12/12 runs per compiler
  give a single digest set).
* `test_traptopo` (new piece_cover vs the reference implementation, whole TrapTopoSelect for every
  op): PASS on nvfortran at OMP_NUM_THREADS=1, 4 and 20 (the last inside make check), on ifx at 1
  (base 24.4 s, new 22.4 s).
  Many-thread runs could not finish on either host: the GB10 was at load ~200 on 20 cores (a t=4
  run needed 10 min wall for 37 s user time; a t=20 run was stopped after 34 min), and on rhel8-A
  (load 85-95 on 48 CPUs) base and new test_traptopo at t=48 both hit the 25-minute timeout.
  The test runs ~50k tiny parallel regions; barrier spinning under oversubscription, not a hang.
* FASCL regression (`db/regressions/fascl/run_fascl_regression.sh`, KLayout 0.28.16): PASSED.
* `make -f Makefile.nvf check`: check-deps 0 missing, check-hotpath (warning only), check-unit
  0 failures (all 30 unit tests incl. test_traptopo at the default 20 threads). check-db failed
  in that run with ASan SIGBUS in the fuzzer because other agents' concurrent `make check` used
  the same `/tmp/magparser_check_$USER` work dir; rerun with a private `CHECK_TMP`
  (`make check-seeds check-db check-review CHECK_TMP=...`): run_fuzz 0 failures, check-review
  0 failures, exit 0. (db/ is not touched by this branch.) Suggestion: default CHECK_TMP to a
  per-checkout or mktemp directory.
* codec bench: 0 mismatches after the round trip (ifx, both builds).

## 6. Risks

* Orphaned worksharing loops in outlined workers (the run_lambda_worker pattern already in
  fascl.f90): the worker's locals are thread-private because each thread calls it. The workers
  are only called from inside their `!$omp parallel`; if a caller is itself inside an active
  parallel region the inner region is nested exactly as the old `parallel do` was.
* contacts_worker / contact_pairs: a thread that gets no iterations still hands back its (empty)
  buffer; slots of a smaller-than-max team stay unallocated with n = 0 and are skipped.
* The overlap sums keep the per-thread order, but the partition of a `schedule(dynamic)` loop is
  run-to-run nondeterministic, before and after (floating-point sum of overlap areas only).

## 7. Left (for the owners / later)

* P1 `trap_merge.f90` snap_core: `buf_push(tb(tid), ..)` per item (FSHARE), and poly_contact /
  poly_resolve / trapsnapround allocate per polygon in TrapBuildEdges.
* P2 `band_exec.f90`: `cp = part_of(..)` returns `type(CompactLayer)` (allocatable components) per
  window / cell / orbit; `design.f90` PreprocessLayer calls `get_environment_variable` per call.
* unowned: `compressed_spatial_index.f90` decode_chunk / compress_chunks_worker (`class(...)`,
  `local_codec%init()` per chunk); `trap_compact.f90` per-chunk allocations; `trap_dedup.f90`
  cover_entry allocates per entry; `datastructures.f90` UnionFind is only type-bound
  (`uf%insert/merge` with `class(UnionFind)`, called per edge in the serial PNum union-find:
  no ping-pong, but polymorphic call overhead on ifx).
* FASCL on ifx: 48-thread CPU time is ~18x the single-thread time for the same lambdas (0.47 s ->
  8.5 s, wall still lower); the STRING lambda dominates (ext pool / PropValue string allocation per
  polygon, malloc contention). Not changed here; worth a per-thread string arena.
* TrapPNum is recomputed for every any-angle topo op (t_pnum ~1.4 s per op on topo_aa, the
  largest topo cost); caching the polygon labels per layer would remove most of it.
