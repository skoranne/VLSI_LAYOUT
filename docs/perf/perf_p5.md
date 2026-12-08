# P5: loading large OASIS/GDSII designs (`decl design`)

Branch `perf/p5_load` (from `perf/engine-performance` @ 7962342). Host: GB10 / DGX Spark, 20 cores,
nvfortran 26.1, shared machine (load average 150-250 during the final runs).

## Result

`decl design d1 = FILE` (load + PNum/extent/compaction post-processing), wall time and peak RSS,
median of 3 runs, base and new interleaved (`src/regress/perf/p5/bench_load.sh`):

| design | flat boxes | base wall | new wall | speedup | base peak RSS | new peak RSS | ratio | load avg (median) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SDT16S_R000.oas (4.5 MB) | 14.3 M | 11.08 s | 5.33 s | 2.1x | 706 MB | 440 MB | 0.62 | 255 |
| MW_R000.oas (24 MB) | 74.8 M | 18.08 s | 10.05 s | 1.8x | 2494 MB | 961 MB | 0.39 | 199 |
| NV_NVDLA_top.gds (479 MB) | 90.3 M | 17.20 s | 9.98 s | 1.7x | 3825 MB | 1887 MB | 0.49 | 155 |

The individual runs (ms and KB) are in the script's work dir:
MW base 18080/20010/12914 ms and 2.49/2.55/2.57 GB; MW new 8333/10240/10054 ms and 0.94/0.98/0.99 GB.
On a quieter machine earlier in the session, the base times were 7.4 s, 11.9 s and 15.0 s.

Peak RSS is **sampled** from `/proc/PID/status` every 50 ms. MAGPARSER resets the kernel
high-water mark through `/proc/self/clear_refs` (`ResetPeakMemory`), so `/usr/bin/time` maxrss and
VmHWM under-report the load peak; the 1.55 GB figure quoted for MW_R000 came from that.

## What was slow (measured)

Base, MW_R000 (970 K placements, 8.77 M cell boxes, 74.8 M flat boxes):

1. **Open** (`ldb_open_opts`, PROPERTY|LOW_MEMORY): the OASIS model kept every placement's
   properties and name strings: the parser's props, `inst.name/props/propv`, and `cell.properties`.
   It also kept the polygons and texts, and compacted the cells only after the whole file was
   parsed, so every cell's expanded boxes coexisted. NVDLA: 2.8 M `LdbInstance` (534 MB) plus the
   vector-growth copies, with the whole 479 MB GDS file resident through mmap.
2. **Flatten** (`ldb_iterate_boxes_hier`): one Fortran `box_callback` per flat box (75-90 M
   calls), each doing a layer lookup and a growing `layer_boxes` append (amortized realloc + copy),
   serial.
3. **Model + flat arrays coexisting**: the model stayed open until the flatten ended, then the
   layers were compacted.

New, MW_R000 phase table (`MAGPARSER_PHASE_TIMERS=1`): load.open 2.2-2.7 s, load.plan 0.9-1.2 s,
load.flatten 6.3 s. The flatten is now mostly `LayerCompact` (cl.* and compact.encode), which is
Fortran in `compact_layer.f90`, outside this task.

## What changed

**src/db**
- `layoutdb_flatplan.cpp` (new), `ldb_flat_plan_create / _nlayers / _layer / _fill_i32 / _free`: a
  layer-major flatten.
  - A validator pass rejects cycles and non-orthogonal placements and bounds the flat count.
  - The builder then copies each cell's own boxes, grouped by layer slot as int32, and its
    placements as integer orthogonal maps (32 B per placement).
  - It counts boxes per slot with a DP over the topological order, splits the work into tasks
    by grain, and fills each layer in parallel (std::thread, `LDB_THREADS`/`OMP_NUM_THREADS`)
    at exact offsets.
  - The output is **bit-identical, in the same order**, to `ldb_iterate_boxes_hier`: slots are
    ordered by first box in the DFS, and the boxes inside a slot follow DFS order.
  - Unsupported input returns NULL with `ldb_last_error`: non-orthogonal placements, a cycle,
    local coordinates beyond int32, or a limit error. The caller then uses the old iterate path.
  - `consume=1` frees each model cell's boxes and placements as soon as the plan holds them.
    It is only allowed after the validator has accepted the whole hierarchy and when no external
    libraries are attached. `*consumed` reports it, and the iterators refuse a consumed model
    (`cells_consumed`).
- `layoutdb.h`: `LDB_OPEN_GEOMETRY_ONLY` (16). The OASIS reader (`oasis.cpp`, `oasis_parser.hpp`)
  then skips properties without building strings, and drops placement names, polygons and texts.
  GDSII (`gdsii.cpp`) does the same for polygons, texts and instance props.
- `layoutdb.cpp`: `apply_low_memory` is split into `ldb_low_memory_cell` (same logic) plus a loop.
  In LOW_MEMORY mode the OASIS reader (at the next CELL / END) and the GDSII reader (at ENDSTR)
  now compact each cell as it ends, so the expanded boxes of all cells never coexist.
- `gdsii.cpp:parse_gdsii`:
  - A header-only pre-scan counts placements and shapes per structure, so the vectors are
    allocated once at their final size. NVDLA's top structure no longer holds old and new
    2.8 M-instance arrays at once.
  - Parsed pages of the read-only mapping are released with `madvise(MADV_DONTNEED)` every
    64 MB. NVDLA open: 1.59 GB to 0.95 GB.
- `oasis_parser.hpp`: per-cell layer-extent cache in `add_box`; `finish()` reserves the instances
  and frees the parser's temporary placements.
- `compact_boxes.hpp:encode_boxes`:
  - Writes through a raw cursor (byte-identical output, checked).
  - Zigzag and delta arithmetic are now done in unsigned, removing the signed-overflow /
    negative-left-shift UB that the new fuzz mode found.

**src (Fortran)**
- `layoutdb_loader.f90`:
  - New `load_via_plan`. It builds the plan from a geometry-only, low-memory open (no disk
    spill), then closes the file. Per layer it allocates `layer_boxes(n)` exactly once and fills
    it through `c_loc`, with no per-box callback and no realloc, then compacts the layer.
  - It is used by `LoadLayoutDBFile` (flatten branch, `part_boxes <= 0`) and
    `LoadLayoutDBFileHier`.
  - `box_callback`'s cold path moved into `layer_filtered` and `register_layer`, which the plan
    path shares, so the layer filter, max_layers and layer order are unchanged.
  - Phase timers: load.open, load.plan, load.flatten, load.iterate.
- `layoutdb_f_api.f90`: interfaces for the plan API, `ldb_last_error`, and `LDB_OPEN_GEOMETRY_ONLY_F`.
- `DEPENDENCIES.txt`: `layoutdb_loader.o` depends on `profiler.o`.

**Tests / tools**
- `src/db/regressions/fuzz/`: harness mode 10 (geometry-only open, consuming plan, fill every
  layer, or the hierarchical iterate when the plan declines). It is added to the bombs and the
  mutation fuzzer.
- `src/regress/perf/p5/bench_load.sh`: interleaved base/new load benchmark with sampled peak RSS,
  watchdog (6.5 GB RSS, 30 GB MemAvailable floor with retry), and comparison of the loaded layer
  table and extent.

Not changed:
- `magparser.f90` (PNumLoop): after the change it takes 0.4 s on MW and is not dominant.
- The viewer/cell-view paths, `part_boxes > 0`, and anything needing placements or info.
  Those still open with properties, because `geometry_only` is only set when neither `info`
  nor `placements` is requested.

## Correctness evidence

- **Plan vs old iterate**, exact per-layer ordered hash of every box (probe `plancheck`):
  IDENTICAL for SDT16S_R000, MW_R000, cdp_tile_top.gds and NV_NVDLA_top.gds, with and without
  consume. Geometry-only and PROPERTY|LOW_MEMORY opens give the same hash.
- **MAGPARSER base vs new**, `exec measure` on every loaded layer plus the layer table and the
  extents: identical for SDT16S_R000, MW_R000, NV_NVDLA_top (33/34/30 layers), SDT16S_R090
  (rotated orientations inside the plan) and SDT16S_R030 (non-orthogonal: the plan declines and
  the old iterate runs on the geometry-only model).
- `bench_load.sh`: the layer table and extent are the same for base and new on all 3 designs.
- `regress.py run --tier quick --modes cpu,gpu`:
  - New: 58 PASS, 0 FAIL, 6 XFAIL (the known `ovlp_sq_gds`, `hier_ovlp`, `hier_fft16`).
  - `regress.py compare base new`: **0 cases differ**.
  - The base run had 2 extra FAILs only because TRAPFIG.exe and RICTCMP.exe were not yet
    built in the worktree.
- `db_oasis_selftest`: 169 passed, 0 failed.
- `db/regressions/xor_regression.sh --quick`: PASS=12 FAIL=0, with 7 KLayout SKIPs because
  KLayout cannot read those files.
- `db/regressions/fuzz/run_fuzz.sh`: 0 failures (111 PASS), including the new mode 10.
- Unit tests (`make -f Makefile.nvf unit_test`):
  - Pass: test_morton, polygonfracture, boxmerge, compact_layer, geom_backend, viewer_index,
    wide_int, predicates, accuracy, measure, trapoverlap.
  - test_contour needs file arguments.
  - test_skiplist does not build on the base branch either (missing `skiplistmodule.mod` rule).
  - test_trapmerge and test_trapbool exceeded my 600 s timeout on the loaded machine; they do
    not use the loader.
  - `Makefile.nvf` on this branch has no `check` target.
- `tools/check_deps.py .`: 0 missing edges.

## Risks

- The plan path handles orthogonal hierarchies only. Non-orthogonal placements (e.g. SDT16S_R030,
  MW_R015) fall back to the per-box callback. That path is still faster on open (geometry-only)
  but not on flatten.
- With `consume`, a failure after consumption has started cannot fall back: the loader stops
  with `error stop "layout load failed"`. The validator runs every check the build can fail
  first, so only allocation failure remains.
- An int32 overflow during the fill is still fatal, with the same message as before, but the
  box it names can differ (the fill is parallel and layer-major).
- `INFO` lines: a new "layer-major flatten not used: <reason>" on fallback. The filtered-box
  count line counts boxes per filtered layer, not per callback.
- `madvise(MADV_DONTNEED)` on the GDSII mapping is safe because the mapping is a read-only
  `MAP_PRIVATE` file mapping: pages fault back in from the file if they are read again.
- `bench_load.sh` timings are noisy on this machine (load 150-250); the ratios held across all
  interleaved pairs.

## What is left

- Compaction (`LayerCompact`, `compact_layer.f90`: cl.shapes/cl.keys/compact.encode) is now about
  60 % of the MW load. It runs serially per layer, after the fill. Running it in parallel across
  layers or chunks, or encoding straight from the plan, is the next step. That code belongs to
  the compact-layer owner.
- The OASIS parse is serial (2-2.7 s on MW/NVDLA). CBLOCK decompression and per-cell parse could
  run in parallel once the cell offsets are known (strict mode tables).
- The plan could support non-orthogonal placements by emitting through the any-angle path, and
  could feed `part_boxes > 0` (per-part compaction) too.
