# Review resolution, workstream W4 (any-angle engine)

Branch `worktree-agent-aa2048ccf3ef4cb9f`, based on master `334dac5`. Runner:
`src/regress/review/w4/run.sh [MAGPARSER.exe]` prints one PASS/FAIL line per test and exits 0
when all pass. It runs the unit executables from the MAGPARSER directory (`test_trapscan`,
`test_trappred`, `test_trapmorph`, `test_traptopo`, `test_replmemo`) and two CTR regressions.
The CTRs need `klayout -b` to write their OASIS inputs (`gen_inputs.py`).

Accuracy checks before and after the change:

| Check | Before | After |
|---|---|---|
| test_trapmerge / test_trapbool / test_trapoverlap | PASS | PASS |
| Gold clips (`run_gold.sh`, snap-rounding tube vs exact and KLayout) | 12/12 PASS | 12/12 PASS |
| Gold outputs, KLayout XOR new vs old | n/a | 0 on all 12. 7 files differ in bytes only, because the trapezoid order is now canonical |
| RICTCMP (synth_s0011, sdt16s_r045_and_0, 3 seeds, 5 ops) | all equal=T | all equal=T, same digests and area2. Only the `traps_raw` statistic changed (it was always 0, see #7) |

| ID | Problem | Resolution (file: function) | Test | Status |
|---|---|---|---|---|
| 1 | Self-intersecting polygons: lobes with winding -1 were lost or mis-merged. A bow-tie gave area 0, and P ∪ Q with Q inside P's clockwise lobe gave 1904 instead of 2000. KLayout uses the per-polygon nonzero rule | `trap_merge.f90`: `TrapBuildEdges`, `poly_contact`, `poly_resolve`, `frag_left_at`. Polygons whose edges meet are snap-rounded alone. If their windings are inconsistent (left winding, or left + w, outside {0, s}), they are replaced by the boundary fragments of their nonzero region. Simple polygons and keyhole polygons keep the old path. Cost: resolved polygons are rounded twice (≤ 2·√2/2 dbu) | `test_trapscan` t_selfint: bow-tie, vertex-crossing bow-tie, figure-eight, P∪Q, double square, pentagram centre (2500, matches KLayout), keyhole, bow-tie AND/NOT/OR. `selfint.ctr` | FIXED |
| 2 | Output order depended on thread and band count (band gather order, treap seed) | `trap_merge.f90`: `sweep_bands` gathers per (op, band) in band order; `sweep_band` resets the RNG per band; `canon_sort` runs at the end of `stitch` and of `TrapBooleanBanded`. Because producers are canonical, `anyangle_ops: store_traps` is deterministic | `test_trapscan` t_determinism (1/3/8/13/20 threads × 0/7/64 bands, order hash). `determinism.ctr`: identical OASIS bytes for 1/4/13/8/20 threads with 0/7/64 bands | FIXED |
| 3 | `process_cluster` matched boundaries with a quadratic scan | `trap_merge.f90: process_cluster`: two-pointer matching on the exact `x_cmp` of left boundaries, then a scan of the equal-x run | t_stripes: 8k→32k corner-touching stripes, 1 thread | FIXED |
| 4 | Snap rounding per cell was O(k²) with identical source segments (copies) | `trap_merge.f90: ident_reps` (hash plus group-by-lowest-index) feeds `TrapSnapRound` and `merge_identical`. Windings are summed into the first copy and order is kept, so the fragments are identical. Adaptive cell splitting was not needed | t_duplicates: 1k vs 4k copies give the single-copy result | FIXED |
| 5 | Seam loops ran over the whole edge y-range instead of the band window (CPU and GPU). `TrapBooleanBanded` rescanned every edge for each band | `trap_merge.f90`: `snap_core` and `snap_gpu_chain` (count and fill loops) clamp `klo/khi` to the window with `fdiv` (declare target). `TrapBooleanBanded` buckets edges once (`edge_bands`) | t_banded: Banded = one-pass seam set; tall parallelogram, 200k vs 800k rows | FIXED |
| 6 | `g_sw` sweep arenas were shared when called inside a parallel region | `TrapSweepMulti`: uses local arenas when `omp_in_parallel()` | t_reentrant: TrapMergePolygons in a parallel region = serial result. Master hangs (timeout at 1200 s) | FIXED |
| 7 | Per-op stats were missing (anomalies, traps_raw, boxes); stitch overwrote `st%boxes` | `sweep_bands`: per-op `res(q)%traps_raw/boxes/anomalies`; `stitch`: `st%boxes = st%boxes + m`; Banded/Polygons accumulate | t_stats | FIXED |
| 8 | Silent paths: non-monotone fragments; an `rlo/rhi` window without a seam was ignored | `snap_core`: counts non-monotone fragments (ERROR plus anomalies). `TrapSnapRound`: rejects a window without a seam (ERROR, anomaly, empty result) | t_window_without_seam | FIXED |
| 9 | int32 overflow of edge, hot-pixel and trapezoid counts | Guards against `I32LIM` in `TrapSnapRound`, `snap_core` (nhot), `sweep_bands` (tot), `stitch`, `merge_identical` | Code review only (needs >2^31 items) | FIXED |
| 10 | Stitch internal procedures relied on host association | `raw_less`, `interior_row` are module procedures with explicit arguments | Covered by every merge/Boolean test | FIXED |
| 11 | Morph micro ears: SHRINK left a convex 1-dbu ear as a sliver (area2 12801 in 2 polygons). GROW left a reflex ear (notch) as a hole | `trap_morph.f90: drop_micro_ears`: the triangle of every dropped ear (`ear .or. kink`) goes into the collar | `test_trapmorph` test_micro_ears: SHRINK 12800 in 1 polygon; GROW of a notched square 28800, 1 polygon, 0 holes | FIXED |
| 12 | IS_RECTANGLE / IS_SQUARE_WITH_ROTATION accepted octagons (area tolerance 0.55·perimeter) | `trap_pred.f90`: `rect_vertex_fit` (every vertex within 1 dbu of the MABR boundary, every MABR corner within 1.5 dbu of a vertex); `poly_hull_mabr` returns the MABR direction | `test_trappred` test_rect_rot_sweep: octagons (two sizes) at 0..90° step 7.5° rejected; rectangles, a square, and snap-rounded rectangles (union of two rotated halves) accepted | FIXED |
| 13 | `poly_props` cleared and walked the whole slope table for every polygon | `trapezoid.f90`: `SlopeTab%slot`, `stab_clear`. `trap_pnum.f90: poly_props` walks only the occupied slots (exact sums, so order does not matter) | test_trapbool / test_trappred / gold (areas unchanged) | FIXED |
| 14 | `trap_topo` piece_cover was O(slabs·nc + Σm² + nr²) per piece | `trap_topo.f90: TrapTopoPieceCover`: active-list slab sweep plus bottom-up merge sort in the exact old order | `test_traptopo`: 35,310 piece checks and 23,904 `TrapTopoSelect` checks (24 ops) against the verbatim old routine. Split strips: 5.68 s → 0.15 s (1400 candidates) | FIXED |
| 15 | `ReplMemoize` was O(ninst²). The patterns-mode identity check was tautological | `repl_trap.f90`: instances bucketed by offset on the rotated rectangle's axes (all-pairs below 32 instances or for non-finite sizes). The pair test is unchanged (`inst_overlap`). The tautological check is removed: the identity check (status 2) runs only when all seven ops were swept | `test_replmemo`: 1500 cases vs all-pairs. 10k instances: 0.32 s → 0.001 s; 1M: 0.13 s | FIXED |
| 16 | `trap_out.cpp` took hole and loop orientation from a long double shoelace and sorted split points by a long double parameter. `ldb_trapset_measure` return codes were ignored (−1 holes were summed). `AnyAngleDigest` ignored the decode status. `AnyAngleMeasure` truncated odd 2A and its int64 sum could overflow | `db/trap_out.cpp`: `loop_orient` (exact cross product at the lexicographically smallest vertex; shoelace only for a degenerate spike), exact split order with `qcmp`. `trap_pnum: TrapPolyOutline` checks rc and counts −1 holes as anomalies. `AnyAngleDigest`: on decode failure prints ERROR and returns −1. `AnyAngleMeasure`: 128-bit 2A sum, half-integer area rounded half up, exact value printed | Gold / test_trappred (holes) / test_trapmorph (holes); RICTCMP and gold outputs unchanged | FIXED |
| 17 | `BANDCHECK FAIL` only printed | `anyangle_ops: AnyAngleBoolean` sets status 4, so the operation fails | Code path (no failing input known) | FIXED |
| 18 | Duplicate `ldb_trapset_*` interfaces with different record types | New `trap_out_capi.f90` (`TrapOutCapiModule`) used by `trap_morph`, `trap_pred`, `trap_pnum`, `anyangle_ops`; `layer_polys` passes trapezoids directly. DEPENDENCIES edges and LIB_OBJS updated. (`trapmerge_main.f90` keeps its own `ldb_ow_*` writer interfaces.) | Build plus all tests | FIXED |
| 19 | Geometry-changing env vars; MERGE(A) ≠ A fast path | Thread and band counts (`MAGPARSER_BAND_SWEEP_BANDS`, `OMP_NUM_THREADS`) no longer change the result (#2), and `MAGPARSER_TRAP_BAND_ROWS` does not either (Banded = one-pass seam set, t_banded). `MAGPARSER_TRAP_SEAM_GRID` and `MAGPARSER_MORPH_FUSE_K` do change geometry by design, so every result computed with them says so in its INFO line. **Fast path: DEFERRED.** With lattice input, snap rounding is already the identity when no edge crosses another and no edge passes through a hot pixel of a vertex it does not own. Deciding that needs the same crossing detection and hot-pixel/edge incidence search that snap rounding itself does, so the "skip" would cost about as much as the work it skips. The only saving would be the fragment/sweep phase, which is not the bottleneck. A MERGE(A) ≠ A difference on non-simple input is the correct, KLayout-matching result (#1), not a bug | determinism.ctr; t_banded | PARTIAL (env documented; fast path DEFERRED) |
| 20 | Found in integration testing: `test_trapscan` aborted at 20+ threads with `ALLOCATE: ~8e13 bytes requested`. Root cause (pre-existing on master, exposed by the new tests): `ensure2_i32/i64/i8` reallocated the sweep arena's per-op arrays (`slb`, `srb`, `rec_r`, `rec_y`, `flb`, `frb`) with `m = max(n, 2*ubound)` whenever the op count changed. Alternating 1-op merges and multi-op Booleans on one arena doubled the capacity on every call until the request reached terabytes. Thread 0's arena alternates most, and high thread counts made the sequence reach it often enough | `trap_merge.f90: ensure2_*`: a change of the op count keeps the capacity; growth doubles only when the rows run out | `test_trapscan` t_arena_toggle (60 alternations on one thread; master aborts) and t_thread_counts (3-op Boolean, banded, merge at 1/2/8/20/40/64 threads, twice each, same order as at 1 thread); full `test_trapscan` passes 3/3 at 20 threads and at 40 and 64 | FIXED |
| — | Coordinator request: module state persisting across RPC jobs | `anyangle_ops: AnyAngleResetState()` (public) resets `anyangle_on` and `anyangle_env_read`, the cached MAGPARSER_AA_PROFILE / MAGPARSER_AA_POLYCACHE toggles (moved from function-local SAVE to module level), and the sweep arenas. The coordinator wires it into `ResetInterpreterState` (controlparser.f90 not edited here) | Build | FIXED (call site pending at merge) |

## Timings (single thread, A/B against master)

| Case | master | this branch |
|---|---|---|
| Corner-touching stripes 8k / 32k (one cluster) | 0.68 s / 7.27 s (×10.7) | 0.28 s / 0.29 s (×1.0) |
| Identical copies 1k / 4k | 0.25 s / 4.06 s (×16.2) | <0.001 s / 0.001 s |
| Banded tall parallelogram 200k / 800k rows | 0.27 s / 3.03 s (×11.3) | 0.38 s / 0.91 s (×2.4) |
| trap_topo piece cover, split strips, 1400 candidates | 5.68 s | 0.15 s |
| ReplMemoize 10k instances | 0.32 s | 0.001 s |

The machine was heavily loaded (load average about 60 on 20 cores). The timing tests compare
growth ratios, not absolute times.

## Notes and risks

- A self-intersecting polygon is rounded twice (alone, then with everything else), so its result
  can move by up to 2·√2/2 dbu instead of √2/2. Simple polygons are unaffected.
- `regress/review/w4/selfint.ctr` cannot test the double-traversed square: the OASIS loader drops
  that polygon before it reaches the engine (db loader, outside W4). `test_trapscan` covers the
  engine behaviour.
- Output trapezoid order changed (it is now canonical). Geometry is unchanged on the gold clips
  and the RICTCMP inputs (KLayout XOR = 0, identical digests), but OASIS bytes differ from master.
