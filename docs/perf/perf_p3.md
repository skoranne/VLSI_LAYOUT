# P3: compact-layer encoding and spilling: transient memory and time

Branch `perf/p3_compactenc`, from `perf/engine-performance` @ 7962342. Machine: aarch64 GB10,
20 cores, shared. The load average was 130 to 210 during the measurements, so timings are noisy.
Memory figures do not depend on load and repeat to within 0.1 B/box.

## What was slow or big (measured)

The measurements use a new driver, `src/regress/perf/p3/compact_peak.f90`. It resets the peak
RSS through `/proc/self/clear_refs` (`5`) before a phase and reads `VmHWM` after it. It reports:

- *total B/box*: peak RSS minus the process baseline, divided by n. This includes the 16 B/box of
  input boxes the caller still holds.
- *transient B/box*: peak RSS minus the RSS held before the phase.

The baseline engine, host path (`OMP_TARGET_OFFLOAD=DISABLED`):

| phase | peak (total B/box) | where it came from |
|---|---|---|
| `CompactEncode` | 32 (wide layers: 60) | `whk(n)` (w,h) keys for the shape table, 8 B/box; `keys(n)`, 8; the LSD radix buffer of the key sort, 8; the `dedup_sorted` shrinking copy, 8. Wide layers: sid 4 + 16 B (key,sid) records + 16 B radix buffer |
| `CompactPack` | 27 | input 16 + hot keys 8 + packed stream (2.5-5) |
| `CompactMergeParts` | transient 13-17 (wide 40-46) | `keys` 8 + `sid` 4 (always allocated) + radix buffer 8 |
| `SaveLayerToSnap` | 64 (transient 48) | host Morton box sort: 24 B (key,box) records + 24 B radix buffer, then an R-tree that is thrown away |

The 8 B/box at-rest figure (2.5-5 B/box cold form) holds only after the pack.

## What changed

- `src/gpu_morton.cu`:
  - **`sort_kv_inplace`** is a new in-place MSD (American-flag) radix sort of a `uint64` key
    array with an optional parallel `uint32` array. It sorts by (k, v) and needs no O(n) scratch.
    Large ranges are distributed in parallel: bucket slots are claimed in blocks of 256 through
    atomic heads, threads move elements along swap chains through slots they own, and the few
    elements that get parked are exchanged afterwards. The buckets are then sorted by the worker
    threads, largest first, with recursion down to a 64-element insertion sort or `std::sort`.
  - `sort_u64` and `sort_u64_i32` use it; the signed `int32` value order is handled by flipping
    the sign bit. These are the host fallbacks of `thrust_sort_u64_host` and
    `thrust_sort_u64_i32_host`, so `CompactSortU64`/`CompactSortPairs` use it too, including
    their callers in `trap_*` and `measure`.
  - The **Morton box sort** (`magparser_cpu_sort_boxes_morton`, used by `SortBoxesHost`) now sorts
    (key, uint32 input position) pairs in place and then gathers the boxes. That pair order is
    the stable order, so the output is the same. The sort needs 12 B/box and the gather 20 B/box,
    against 48 B/box before.
  - `MAGPARSER_SORT_INPLACE=0` restores the LSD sorts.
  - All of these are total orders, so the results are identical.
- `src/compact_layer.f90`:
  - `CompactEncode` (`unique_shapes`): the shape table comes from fixed-size (16384-entry)
    per-thread hash sets in one up-front allocation. With more than 8192 shapes per thread, 4M-key
    chunks are sorted and merged instead. Neither path builds an n-sized `whk`.
  - `dedup_sorted` no longer makes a shrinking copy. The hot arrays may be longer than `n`
    (`keys(1:n)` is the hot form), and `CompactPack` releases them as before.
    `test_compact_layer.f90` now compares `keys(1:n)`.
  - `CompactMergeParts`: if a bound computed from the part headers (`cbits`, `grid`, origin)
    already rules out the wide layout, the keys are written in final form and there is no
    `sid(ntot)` array.
- `src/compact_layer.f90`, a later commit made at the coordinator's request after P5 found
  `LayerCompact` to be about 60% of the MW_R000 load. `cl.scan` used to make three passes
  (origin, gcd, qmax) and the shape table needed a fourth. It is now one parallel pass that
  computes:
  - the minimum and maximum centre sums;
  - the grid, as the gcd of the offsets from box 1 (this generates the same lattice as the
    offsets from the origin);
  - `qmax = (max - origin) / grid`, which is exact because the grid divides every offset;
  - the per-thread shape hash sets, each thread tracking its own overflow with no shared flag.

  `dedup_sorted` first counts duplicates in parallel and skips the serial compaction when there
  are none. A compaction now reads the boxes twice (scan, keys) before the sort.
- `src/diskdesign_impl.f90`: the sort step of `BuildTree` is now `SortLayerBoxes`.
  `SaveLayerToSnap` sorts when `BuildTree` would have sorted (no valid tree and not SORT) and
  skips the R-tree. The R-tree was never written (the RTREE bit is masked), and both callers
  clear the layer after the save.

## Before and after

These were measured before the scan-pass fusion commit. That commit leaves memory unchanged and
makes encode faster. Medians of up to 3 interleaved base/new runs (count in brackets). A watchdog skipped some 60M
runs when the machine's available memory dropped below 30 GB. Synthetic layer: 64 shapes, ~0.1%
duplicate boxes. "MW" is the first n boxes of `MW_4x4_sd1_L2000_D10.bin` (real mesh data). At
60M boxes this layer needs the wide layout.

### Host path (`OMP_TARGET_OFFLOAD=DISABLED`)

| data | phase | n | total B/box base -> new | transient B/box base -> new | time s base -> new |
|---|---|---|---|---|---|
| synth | encode | 10M | 32.2 -> 24.5 | 16.2 -> 8.5 | 0.87 -> 0.57 (3/3) |
| synth | encode | 30M | 32.0 -> 24.4 | 16.0 -> 8.4 | 2.72 -> 1.45 (3/3) |
| synth | encode | 60M | 32.0 -> 24.3 | 16.0 -> 8.3 | 4.90 -> 2.18 (3/3) |
| synth | pack | 10M / 30M / 60M | 26.9 / 27.1 / 27.2 -> 27.2 / 27.4 / 27.4 | 10.9-11.2 -> 11.2-11.4 | 0.09-0.24 -> 0.10-0.49 (noise) |
| synth | merge (8 parts) | 10M | 18.5 -> 12.2 | 15.0 -> 8.3 | 0.53 -> 0.37 (3/3) |
| synth | merge | 30M | 16.4 -> 11.9 | 12.8 -> 8.1 | 1.31 -> 0.89 (3/3) |
| synth | merge | 60M | 16.3 -> 11.8 | 12.7 -> 8.0 | 3.08 -> 2.83 (2/2) |
| synth | save (snappy) | 10M | 64.2 -> 36.9 | 48.2 -> 20.9 | 2.72 -> 2.13 (3/2) |
| synth | save | 30M | 64.1 -> 36.6 | 48.1 -> 20.6 | 7.88 -> 6.00 (2/3) |
| synth | save | 60M | 64.0 -> 36.2 | 48.0 -> 20.2 | 18.7 -> 9.8 (2/1) |
| MW | encode | 20M | 32.1 -> 24.3 | 16.1 -> 8.2 | 1.65 -> 1.01 (2/2) |
| MW (wide) | encode | 60M | **60.0 -> 28.2** | 44.0 -> 12.2 | 6.90 -> 2.78 (2/3) |
| MW | pack | 20M / 60M | 28.9 / 31.4 -> 28.9 / 31.5 | 12.9 / 15.4 -> 12.9 / 15.5 | 0.43 / 1.00 -> 0.25 / 0.76 |
| MW | merge | 20M | 16.9 -> 17.2 | 12.2 -> 12.2 | 0.88 -> 1.07 (3/3) |
| MW (wide) | merge | 60M | **44.3 -> 17.1** | 39.5 -> 12.0 | 3.16 -> 1.73 (2/3) |
| MW | save | 20M | 64.1 -> 36.5 | 48.1 -> 20.5 | 3.93 -> 6.93 (noise, 3/3) |
| MW | save | 60M | 64.0 -> 36.1 | 48.0 -> 20.1 | 11.9 -> 6.4 (3/3) |

Forced wide layout (`MAGPARSER_COMPACT_FORCE_WIDE=1`, 8M boxes, 8 threads): encode goes from 59.9
to 28.2 total B/box. The merge transient goes from 43 to 12 B/box.

Growth: bytes/box are flat in n both before and after, so the peak is a constant factor of n.
The new peaks are 24 B/box for encode (16 input + 8 keys) and 20 B/box transient for save. The
time ratio new/base at 60M is 0.45 for encode and 0.5 for save (host path).

At 20 threads a fixed ~5-10 MB of thread-stack and arena pages remains in use. This is the
0.2-0.5 B/box at 10M visible in the pack rows.

### MW_R000 load (`decl design`, P5 loader), compaction time

The binaries are `perf/p5_load` (P5 alone) and a scratch merge of this branch with
`perf/p5_load` (not committed here). Each value is the sum of `compact.encode` over the 23
layers, from `MAGPARSER_PHASE_TIMERS`. Runs were interleaved; load average 93-106.

| run | P5: compact.encode / load.flatten / wall | P5+P3: compact.encode / load.flatten / wall |
|---|---|---|
| 1 | 5.00 / 5.52 / 8.34 s | 3.05 / 3.61 / 7.16 s |
| 2 | 4.38 / 4.81 / 7.15 s | 2.03 / 2.45 / 5.95 s |
| 3 | 5.08 / 5.58 / 9.21 s | 4.02 / 4.62 / 8.09 s |
| **median** | **5.00 / 5.52 / 8.34** | **3.05 / 3.61 / 7.16** |

The loaded layer table (names, box counts, extent) and every `COMPACT` stats line (n, grid,
shapes, cbits, sbits, bytes/box) are identical.

The phase split on P5 (run 3) was:

| phase | time |
|---|---|
| cl.scan | 1.43 s |
| cl.dedup_mbr | 0.87 s |
| cl.shapes | 0.76 s |
| cl.keys | 0.75 s |
| cl.sort (GPU) | 0.11 s |
| pack and release | ~1.0 s |

The 23 layers are still compacted one after another; each compaction is parallel inside.
Compacting layers concurrently needs a change in the loader (`layoutdb_loader.f90`, P5's file)
and would add up the per-layer peaks. Device sorts serialise on the sort mutex.

### Default (GPU sort) path

Here the key sort runs on the device, so the host-side change is the shape table and the merge
sid array:

| phase | n | total B/box base -> new | time s base -> new |
|---|---|---|---|
| encode | 10M / 30M | 31.9 -> 24.3 / 31.9 -> 24.2 | 0.58 -> 0.97 / 1.34 -> 0.80 (noise) |
| merge transient | 10M / 30M | 13.9 -> 8.3 / 12.7 -> 8.1 | 0.60 -> 0.45 / 0.76 -> 0.62 |
| save transient | 10M / 30M | 8.2 -> 6.1 / 8.3 -> 6.2 | 2.7 -> 3.2 / 6.5 -> 6.8 (noise) |

The device memory of the GPU sorts (key copy plus Thrust temporaries) does not show in RSS and is
unchanged.

### Sort micro-benchmark (standalone, same code, under load)

(key u64, int32) pair sort, many repetitions, LSD (old) vs in-place (new), total seconds:

| n | old | new |
|---|---|---|
| 100 | 0.36 | 0.14 |
| 1,000 | 0.30 | 0.10 |
| 10,000 | 0.61 | 0.27 |
| 60,000 | 1.42 | 0.75 |
| 200,000 | 7.97 | 1.49 |
| 2,000,000 | 1.08 | 0.23 |

Plain `uint64` sorts at 10-50M were within ±30% of the LSD sort, in both directions, under load.

## Correctness evidence

- **Digests.** The driver digests the cold form (packed stream, block bases, widths, offsets,
  MBRs, shape table, sidpack, header) or the snap file bytes. They are identical base vs new for
  every run above, in both offload modes: synthetic 64, 7, 6000 and 65536 shapes, merges of 3 and
  8 parts, the forced-wide layout, and the MW prefixes (including the naturally wide 60M case).
- **Standalone sort stress test.** Sizes 0 to 3M across 8 distributions (all equal, sorted,
  reverse, 90% one key, sparse bits, 4 keys, top bit set) were checked against `std::sort` of the
  pairs: 0 failures at the default thread count and at 3 threads. It is also clean under
  ThreadSanitizer.
- **Unit tests.**
  - `test_compact_roundtrip`, `test_spill_format` and `test_clw_fuzz` pass with offload
    DISABLED and MANDATORY.
  - `test_compact_roundtrip` also passes with `MAGPARSER_COMPACT_FORCE_WIDE=1`.
  - `test_compact_layer` passes on real data with duplicates (MW prefix plus 1M repeated boxes,
    `dup_removed=1000000`) and on the SED files, in both modes.
- **`make -f Makefile.nvf check`:**
  - check-deps: 0 missing edges.
  - check-unit: 0 failures, including `test_trapmerge`, `test_trapbool`, `test_trapscan` and
    `test_traptopo` at 20 threads. `test_trapmerge`, `test_trapbool` and `test_trapscan` also
    pass at `OMP_NUM_THREADS=1`.
  - check-review: 0 failures.
  - check-db: 0 failures with a private `CHECK_TMP`. The first `make check` run reported ASan
    "BUS" fuzz findings in `db/`, a library this branch does not touch. Another agent's
    `make check` was writing to the same default `/tmp/magparser_check_$USER`, so the two runs
    collided. The rerun with `CHECK_TMP=/tmp/p3_check_tmp` was clean.
- **Quick tier, cpu+gpu.** `regress.py compare` of base vs new: every case SAME except
  `snapround_quick`, which failed in the new run only because `TRAPFIG.exe` had not been built
  yet. Rerun after building it: PASS. Both runs: 58 PASS and the 6 known XFAILs.
- **Rational gold check (`run_gold.sh`, real clips).** 12/12 with this branch's `TRAPBOOL`
  (12/12 base). All 12 `*_ours.oas` outputs are byte-identical to base, because the shared pair
  sort is a total order.
- **MW_R000 load (P5 loader).** Layer table, extent and `COMPACT` stats lines are identical.

## Regression test

`src/regress/perf/p3/run.sh [libdir]` builds the driver against `libdir/libmagparser.a` and runs
an 8M-box synthetic layer on the host path with 8 threads. It fails on either of two conditions:

1. A peak exceeds its limit:
   - encode total: 27 B/box
   - pack total: 29
   - merge transient: 11
   - save transient: 24
   - wide encode total: 33
   - wide merge transient: 17
   - many-shapes encode total: 27
2. A digest differs from the pre-P3 engine's.

Against the base library it reports 6 failures. Against this branch it reports 0. It needs
Linux (`/proc/self/clear_refs`) and about 0.5 GB.

## Risks

- `CompactSortPairs`/`CompactSortU64` are shared with the trapezoid engine (`trap_merge`,
  `trap_pnum`, `measure`). Their results are unchanged because the sorts are total orders, but
  their timing changes. Small and medium pair sorts got faster in the micro-benchmark.
  `MAGPARSER_SORT_INPLACE=0` is the escape hatch.
- The hot `keys`/`sid` arrays can now be longer than `n` between `CompactEncode` and
  `CompactPack`. Every in-tree reader uses `keys(1:n)`; new code must do the same.
- The merge bound is conservative. If it cannot rule out the wide layout, the old path with the
  sid array is used.

## What is left

- **`LayerCompact` (design.f90, P2's file).** It packs while the input boxes (and any R-tree) are
  still allocated, so the pack step (16 input + 8 hot + 2.5-5 packed = 27-31 B/box) is now the
  peak of a compaction. Calling `release_expanded(L)` after a successful `CompactEncode` and
  before `CompactPack` would drop the peak to 24 B/box (the encode). `LayerAppendPart` is the same.
- **`writeSingleLayer` (magparser.f90)** calls `LayerExpand(L)`, which builds an R-tree before
  `SaveLayerToSnap`. `LayerExpand(L, build_tree=.false.)` would skip that tree for compact
  layers. The compact decode is already in Morton (SORT) order, so the file is the same.
- **Loader (P5):** compact independent layers concurrently, for example two or three at a time
  under a memory budget.
- **Device sorts** still copy the keys to the device plus Thrust temporaries (about 16 B/box of
  unified memory on GB10). An in-place device sort was out of scope.
