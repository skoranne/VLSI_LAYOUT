# Performance work, December 2026 (branch `perf/engine-performance`)

The branch is based on `master` 7962342, after the review fixes. Five workstreams were developed
on separate branches and then merged here. Boost.Polygon code was left alone on purpose, because
it is being replaced with native Fortran.

The rules for every change:
- results must not change: quick-tier digests are unchanged on CPU and GPU, and `make check`
  passes;
- for the any-angle work, the rational gold clips stay at 12/12 and RICTCMP stays
  bit-identical.

Timings were taken on the shared GB10 at load averages of 50 to 250. They are medians of
interleaved A/B runs; read growth ratios, not single numbers.

| Doc | Area | Main result |
|---|---|---|
| [perf_p1.md](perf_p1.md) | Snap rounding on the GPU | The identical-edge merge moved to the device, and the GPU threshold dropped from 2M to 500k edges. `TrapSnapRound` on 18M edges takes 0.55 s, against 1.13 s on the old GPU path and 2.48 s on the CPU. SDT16S_R030 AND+XOR end to end: 73.6 → 67.5 s. |
| [perf_p2.md](perf_p2.md) | Compact trapezoids and banded any-angle ops | `CompactTrapModule` stores idle any-angle layers at about 4.2 B/trap (zstd needs 4.0–6.7). Banded Booleans are exactly equal to the one-pass result. With one band at a time, the working memory is bounded by a band. Both features are opt-in. |
| [perf_p3.md](perf_p3.md) | Compact encode / merge / spill memory | Peak B/box: encode 32 → 24 (wide layers 60 → 28), merge transient 13 → 8, spill 48 → 21. Encoding 60M boxes: 4.9 → 2.2 s. Sorting is now an in-place radix sort. |
| [perf_p5.md](perf_p5.md) | OASIS/GDS load | A layer-major flatten plan fills each layer at its exact size, in parallel, and frees the model as it goes. A geometry-only open skips the rest. Load is 1.7–2.1× faster, with 1.6–2.6× lower peak RSS (MW_R000: 18.1 s / 2.49 GB → 10.1 s / 0.96 GB). |
| [perf_p6.md](perf_p6.md) | OpenMP hot paths (ifx hazards) | New `tools/hotpath_audit.py` (`make check-hotpath`, warnings only). Fixes for false sharing and per-iteration allocation in PNUM merge, TrapPNum and trap_topo; box codec loops no longer go through type-bound calls. ifx at 48 threads: codec 0.72×, pnum edges 0.76×, topo cover 0.93×. |

Integration changes made on this branch:
- `make check` uses a temp directory per checkout. Concurrent runs in different worktrees
  used to collide in one shared temp directory.
- `LayerCompact` frees the expanded boxes before `CompactPack`, which lowers the compaction peak.

## New switches

| Switch | Default | Meaning |
|---|---|---|
| `MAGPARSER_TRAP_GPU_MIN` | 500000 | Edge count from which snap rounding runs on the GPU |
| `MAGPARSER_TRAP_GPU_IDENT=0` | on | Keep the identical-edge merge on the host |
| `var anyangle_band N` / `MAGPARSER_AA_BAND_EDGES` | -1 (automatic) | Any-angle Booleans, load merges and morphology in bands of about N edges, one per thread; 0: always one pass. The result does not depend on it (see [perf_memory_anyangle.md](perf_memory_anyangle.md)) |
| `MAGPARSER_TRAP_BUDGET_GB` | 0.25 | Trapezoid layers kept expanded between two CTR lines; above it the ones used least recently are packed |
| `MAGPARSER_COLD_RAM_GB` | half of the memory | Resident size above which new packed any-angle blocks go to disk (also when less than 10 % of the memory is available). 0: always, negative: never |
| `MAGPARSER_COLD_DIR` | `var temp_folder` | Directory of the file they go to |
| `MAGPARSER_COLD_CODER=1` | off | The coders of the disk blocks for blocks in memory too: smaller and slower |
| `MAGPARSER_AA_BAND_CHECK=1` | off | Also run one pass and compare, record for record |
| `var anyangle_compact 0/1/2` / `MAGPARSER_AA_COMPACT` | 0 | Cold form of idle trapezoid layers: 0 zstd, 1 CompactTrap, 2 the smaller of the two |
| `MAGPARSER_SORT_INPLACE=0` | on | Go back to the old out-of-place sorts |

## Still open
- **The any-angle CPU sweep** (`TrapSweepMulti`) is now 60–75% of any-angle Boolean time. The
  next steps are a row-windowed sweep and moving the sweep to the GPU.
- **Loader.**
  - It compacts layers one after another; compacting several at once is still to do.
  - The OASIS parse is serial (2–2.7 s on MW/NVDLA).
  - Non-orthogonal placements still go through the per-box callback.
- **Other hot-path items** (listed in perf_p6.md):
  - `trap_merge` `snap_core` uses shared per-thread push buffers;
  - `band_exec` `part_of` copies a `CompactLayer` per window;
  - `PreprocessLayer` calls getenv on every call.
- **GPU memory budget.** The GPU snap-rounding chain still ignores `MAGPARSER_GPU_MEM_BUDGET`;
  only the new merge checks it.
- **Full MW_R030/R045 runs** were not possible while other jobs shared the machine.
