# Any-Angle (Non-Rectilinear) Engine: Status, TODOs, GPU & 100B-Shape Plan

## 1. Current Status (`anyangle-booleans` branch)

| Capability | Status | Modules / Entrypoints | Verification |
|---|---|---|---|
| Exact integer/i128 predicates & canonical trapezoids | Done | `wide_int.f90`, `exact_predicates.f90`, `trapezoid.f90` (`!$omp declare target`) | `test_wide_int.exe`, `test_predicates.exe`, `test_trapoverlap.exe` |
| Single-layer OR (snap rounding + band-parallel sweep) | Done | `trap_merge.f90`, `TRAPMERGE.exe` | `test_trapmerge.exe`, `regress/anyangle/run_merge.sh` |
| Two-layer Booleans (`OR`, `AND`, `NOT`, `XOR`, `BNOTA`, `SELF2`) | Done | `trap_merge.f90`, `TRAPBOOL.exe`, `anyangle_ops.f90` | `test_trapbool.exe`, `regress/anyangle/run_bool.sh`, rational gold `regress/anyangle/gold/run_gold.sh` (max `H_inf <= 0.5 dbu` vs KLayout `1.49 dbu`) |
| Canonical PNUM & exact lattice outlines / hole counts | Done | `trap_pnum.f90`, `db/trap_out.cpp` (`ldb_trapset_polys`, `ldb_trapset_measure`, `ldb_trapset_loops`) | `kl_pnum_check.py`, `exec measure` |
| Polygon-level Topologicals (`INTERACT`, `CUT`, `TOUCH`, `INSIDE`, `OUTSIDE`, `EQUAL`, `DISJOINT`, `MEET`, `OVERLAPS`, `COVERS`, `COVEREDBY`, `CONTAINS` + `NOT_*`) | Done | `trap_topo.f90`, `anyangle_ops.f90` | `regress/anyangle/helpers/kl_topo.py` |
| Morphology (`GROW`, `SHRINK`, `SIZE`, closing/opening, isotropic mode=2 & anisotropic E/N/W/S) | Done | `trap_morph.f90`, `anyangle_ops.f90`, `controlparser.f90` | `test_trapmorph.exe`, `SDT16S_R015` vs KLayout (`pass=7 fail=0`; `id_close` 4.8x and `id_open` 10.2x lower error than KLayout) |
| Polygon Predicates (rotation-invariant: `AREA`, `PERIMETER`, `VERTEX`, `HOLES`, `WIDTH`, `LENGTH`, `ASPECT_RATIO`, `DIAMETER`, `COMPACTNESS`, `SOLIDITY`, `CONVEX_CRITERIA`, `CONCAVE_CRITERIA`, `IS_RECTANGLE_WITH_ROTATION`, `IS_SQUARE_WITH_ROTATION`, `NOTCH`, `ENCLOSE_RECTANGLE`; orientation-specific: `IS_RECTILINEAR`, `IS_45`, `IS_RECTANGLE`, `IS_SQUARE`; all `+ NOT_*` complements & compound ranges `> a < b`) | Done | `trap_pred.f90`, `anyangle_ops.f90`, `controlparser.f90`, `db/trap_out.cpp` (`ldb_trapset_loops_poly_off`, 64-bit trapezoid indexing) | `test_trappred.exe` (0/1/15/30/45/90/137°, `NOT_*`, ranges, large coords, >256-crossing comb, non-rect & hole-vs-notch regressions) |
| FASCL properties (`AREA`, `PERIMETER`, `VERTICES`, bbox) & `CONNECT` / `NET_ID` | Done | `fascl.f90`, `fascl_connect.f90`, `property_table.f90` | `db/regressions/fascl/run_fascl_regression.sh` |

---

## 2. Remaining Functional TODOs (Concrete Implementation Plan)

### TODO-1: Any-angle OASIS output with FASCL properties (`exec oasout`)
- **Gap**: `prop_oasis.f90:132` rejects any-angle layers.
- **Plan**:
  1. Group `L%traps` by PNUM ordinal (`L%props%poly_boxes` / `poly_start`), call `ldb_trapset_polys` per PNUM polygon (or extend `db/prop_oasis_writer.cpp` with `fpo_begin_anyangle_layer` accepting CSR lattice polygons directly).
  2. Emit OASIS `RECTANGLE`/`CTRAPEZOID`/`TRAPEZOID`/`POLYGON` records with attached per-polygon `PROPERTY` records and strict tables.
  3. Verify round-trip via KLayout Python reader (`pya.Layout` + `region ^ gold == 0` and property equality).

### TODO-2: Edge-level Topological Selectors (`*_EDGE`)
- **Gap**: `AnyAngleTopoCode` in `anyangle_ops.f90` only handles polygon-level operators.
- **Plan**:
  1. Extract unbridged oriented boundary segments of `A` and `B` via `ldb_trapset_loops`.
  2. Spatial grid index on `B`'s trapezoids + boundary segments; classify each edge of `A` against `B` using exact `i128` segment-trapezoid / collinear-overlap predicates (coincident, interior, exterior, crossing).
  3. Output selected edge segments (or thin markers/edge-layer representation matching `design_topo_impl.f90`).

### TODO-3: `TRAPBOOL.exe` Morphology & Topological CLI + Rational Morphology Gold
- **Plan**:
  1. Extend `trapbool_main.f90` with `-morph GROW:d,SHRINK:d` and `-topo OP` so standalone regression scripts can test morphology and topologicals without full CTR overhead.
  2. Extend `regress/anyangle/gold/gold_check.py` with an exact rational Minkowski-sum / edge-offset oracle (exact rational offset lines + exact miter intersections for `d`) on rotated clips (`15°`, `30°`, `45°`) to bound `H_inf` of `TrapMorph` against exact rational morphology (just as `gold_check.py` does for Booleans).
  3. Eliminate residual 1-dbu concave-notch pinholes in `TrapMorph` on rotated staircased edges by merging near-collinear consecutive collar segments before snap rounding (or offsetting the simplified contour when edge length <= 2 dbu).

---

## 3. Accuracy & Verification Strategy

1. **Exact Rational-Integer Gold (`fractions.Fraction`)**:
   - Booleans: slab sweep cut at every exact vertex and crossing (`regress/anyangle/gold/gold_check.py`), asserting `H_inf <= 0.5 dbu` (theoretical snap-rounding tube) and exact set identities (`OR = NOT + AND + BNOTA`, `XOR = OR - AND`).
   - Morphology: exact rational offset-polygon oracle on 15°/30°/45° clips asserting `H_inf <= 1.0 dbu` and exact inclusion (`A - GROW(A) == 0`, `SHRINK(A) - A == 0`).
   - Topologicals: exact rational DE-9IM matrix (`I/B/E` intersections) on random & rotated clips.
2. **Rotation Invariance (`1°` full sweep `0°..359°` & `15°` increments)**:
   - Full `0°..359°` resumable sweep via `regress/anyangle/run_359_sweep.py` (merge + FASCL props, Booleans, polygon-level topologicals with `MAGPARSER_FORCE_TRAP=1` at `R000`), plus full designs (`SDT16S`, `MW`, `SDT6X6`) via `regress/anyangle/run_mag_rot.sh` and `regress/anyangle/run_bool.sh`.
   - Check polygon count, hole count, `|dA| <= 0.7072 * P`, `|dP| <= 1.5 * V`, algebraic identities, and polygon-predicate invariance (`test_trappred.exe` + CTR rotated-design predicate sweeps).
3. **Differential Fuzzing**:
   - `test_trapmerge.exe`, `test_trapbool.exe`, `test_trapmorph.exe`, `test_trapoverlap.exe` with brute-force exact winding-number sampling + band-count invariance (`nbands = 1` vs `nbands = K`).

---

## 4. GPU Deployment Plan (NVIDIA Grace-Blackwell GB10 / H100 / B200)

Current GPU footprint: `gpu_morton.cu` (CUB/Thrust radix sort for `CompactSortPairs`), `trapezoid.f90` (`!$omp declare target` on all exact predicates). `TrapSnapRound`, `TrapSweepUnion`, `TrapPNum`, `TrapTopo`, `TrapMorph`, `TrapPred` currently execute on CPU OpenMP.

**G1 step 1 (done, branch `feat/trap-gpu-snapround`): crossings phase on the GPU.** `trap_cross_gpu`
(`trap_merge.f90`, OpenMP target, `MAGPARSER_OFFLOAD` builds only) runs the proper-crossing search of
`TrapSnapRound`: one work item per cell registration (the edge against the later registrations of its
cell), pass 1 counts and keeps the first key, pass 2 takes slots with an atomic counter and refills
only items with 2+ crossings. The pair test `cross_pair` is shared by the CPU loop and the kernels
(integer / i128 only). Switches: `MAGPARSER_TRAP_GPU=0|1` (force CPU / GPU), default GPU when the
candidate pair count `sum k(k-1)/2 >= MAGPARSER_TRAP_GPU_MIN` (5e7) outside parallel regions;
`MAGPARSER_TRAP_GPU_CHECK=1` runs both and prints `TRAP_GPU_CHECK: PASS|FAIL` (anomaly on FAIL);
`MAGPARSER_TRAP_GPU_PROFILE=1` prints the kernel/transfer split and the `t_grid` split.
Same commit: `i128_divmod` starts at bit 31 when the quotient fits 32 bits (exact; CPU t_cross
2-2.8x faster). Measured on the GB10 (MW_R015 68/20 x 69/20, 34.3M edges, 508M pair tests, 87.9M
crossings; best of 3, shared host): t_cross baseline CPU 5.03 s, new CPU 1.78 s, new GPU 1.67 s
(pack+H2D 0.29, count 0.65, fill 0.51, D2H 0.15); Boolean t_total ~49 s either way. So after the
CPU speed-up the 20 Grace cores and the GPU are about even on this phase: cells hold <= 54
registrations (no load imbalance), the kernels are bound by 64-bit integer multiplies, and t_cross
is ~3-5% of a Boolean. The GPU pays off only once grid build, crossings, hot-pixel sort and hits
stay device-resident (no per-phase round trip).

**G1 steps 1-5 (done, branch `feat/trap-gpu-snapchain`): the whole snap-rounding chain on the
device.** `snap_gpu_chain` (`trap_merge.f90`) maps the edges once and returns only the merged
fragments: registrations counted / scanned / filled by OpenMP target kernels (same cell walk as
`edge_cells`) and sorted by cell with CUB; crossings (`cross_pair`) and seam pixels written into
one device key array with the vertex keys; hot pixels sorted / uniqued / windowed and sorted by
cell with CUB; hits per registration (`pixel_hits_segment`, plus an exact int64 line/square
reject filter `pix_line_miss`), scanned, filled, CUB-sorted; fragment chains, identical-fragment
merge and compaction in CUDA (`trap_gpu_frag_*` in `gpu_morton.cu`: one 64-bit hash sort, exact
fallback to a two-pass lexicographic sort when a hash run holds different fragments). Device
primitives take `use_device_addr` addresses; the D2H goes into host memory first-touched by all
threads (untouched pageable memory ran at ~0.25 GB/s). Switches: `MAGPARSER_TRAP_GPU=0|1`;
default GPU when `E%n >= MAGPARSER_TRAP_GPU_MIN` (now edges, default 2e6) outside parallel
regions; `MAGPARSER_TRAP_GPU_CHECK=1` runs CPU and GPU and compares every phase element by
element (registrations, crossing multiset + counters, hot pixels, hits, final fragments);
`MAGPARSER_TRAP_GPU_LEXSORT=1` forces the exact merge sort (testing); a device failure falls
back to the CPU path. Exact: check PASS on the 12 gold clips, 536 band snaps of bandinv,
SDT16S R015/R030/R045, MW_R015. GB10 (shared, load 11-34), best of 3, s:

| phase | SDT16S_R015 CPU | GPU | MW_R015 CPU | GPU |
|---|---|---|---|---|
| grid (incl. H2D) | 0.336 | 0.265 | 1.242 | 0.712 |
| cross | 0.079 | 0.070 | 2.714 | 1.258 |
| hot | 0.158 | 0.040 | 1.592 | 0.369 |
| hits | 0.153 | 0.077 | 3.249 | 1.654 |
| frag (incl. D2H) | 0.348 | 0.128 | 5.983 | 2.001 |
| snap rounding | 1.07 | 0.58 | 14.8 | 6.0 |

MW_R015 AND t_total 66.6-75.8 s CPU vs 55.5-63.7 s GPU (sweep 45-53 s, write ~13 s dominate):
the next step is G2 (banded sweep).

| Phase | Bottleneck on Large Layouts | GPU Kernel Design | Expected Speedup |
|---|---|---|---|
| **G1: Snap-Rounding Grid & Crossings** (`TrapSnapRound`) | `t_grid`, `t_cross`, `t_hits` (~55–70% of Boolean time) | 1. GPU edge->cell registration (2-pass count + CUB prefix sum + scatter).<br>2. GPU CUB radix sort `(cell_id, edge_id)` (`gpu_morton.cu`).<br>3. CUDA kernel (1 warp/cell, `__int128` exact orientation & rational crossing) emitting hot pixels.<br>4. GPU CUB sort + unique hot pixels.<br>5. GPU fragment split & identical-fragment winding reduction (`cub::DeviceReduce::ReduceByKey`). | 8–20x |
| **G2: Band-Parallel Sweep** (`TrapSweepUnion`) | `t_sweep` (~25–35% of Boolean time) | Partition Y into `B = 4096..65536` narrow horizontal bands (so active-edge set per band fits in GPU L1/shared memory / L2). Launch 1 warp or CTA per band using a flat sorted active array (replacing pointer-chasing treap for small active sets `<= 256`, falling back to CPU/HBM treap only for ultra-dense bands). | 5–15x |
| **G3: Morphology Collar Generation** (`TrapMorph`) | `t_loops` + `t_collar` | Port boundary edge/loop extraction (`db/trap_out.cpp` `ldb_trapset_loops`, currently CPU `std::thread`) to GPU — or emit directed boundary edges directly from canonical trapezoids on GPU — then run 1 thread per vertex to compute `(ox, oy)` miter/bevel caps and emit CSR collar polygons directly in device memory feeding **G1**. | 10–30x |
| **G4: Topological & CONNECT Pair Filtering** (`TrapTopo`, `fascl_connect`) | `t_pairs` broad + narrow phase | Reuse `trapezoid.f90`'s existing `!$omp declare target` `trap_overlap_positive` / `trap_contact` kernels over GPU spatial grid / LBVH pairs. | 10–25x |

---

## 5. 100-Billion-Shape Scalability Architecture (Out-of-Core Banded Streaming)

At **100B shapes**:
- Raw vertices (~400B int32 pairs) = ~3.2 TB; canonical trapezoids (~150B * 40 B) = ~6 TB.
- **Cannot reside uncompressed in host RAM or GPU HBM.**

### Streaming Pipeline (extending `band_exec.f90` + `db/mvi` + `CompactLayer`)
1. **Compressed On-Disk Spatial Tile/Band Index (`MVI` / `CompressedTrapezoidChunk`)**:
   - Store any-angle layers as Y-partitioned bands of compressed canonical trapezoids (delta-encoded `y1, dy` + dictionary-encoded slope `(dx, dy)` + zstd/nvCOMP decompression directly into GPU memory). Typical VLSI designs have <64 distinct slopes per rotated layer -> ~4–8 B/trapezoid compressed (~600 GB–1.2 TB on NVMe/Lustre for 100B shapes, ~50–100 MB per active band).
2. **Band-by-Band Streaming Execution (`AnyAngleBandedRun`)**:
   - Divide die Y-extent into `M` bands sized so `(A_band + B_band + halo)` fits in GPU memory (~2–4 GB/band, e.g., 50M–100M shapes/band).
   - **Halo `H`**:
     - Booleans (`OR/AND/NOT/XOR`): `H = 1 dbu` (snap-rounding pixel radius!).
     - Morphology (`GROW/SHRINK/SIZE d`): `H = |d| + 1 dbu`.
     - Select all raw input polygon edges whose Y-span intersects `[y_lo - H, y_hi + H]` **keeping their exact unclipped lattice endpoints** (clipping raw input edges at band seams would round endpoints and tilt slopes); canonical trapezoids can be clipped exactly at integer `y` by re-anchoring `k` (`trapezoid.f90:12`). Run GPU **G1 + G2** on band `k`, discard output outside `[y_lo, y_hi]`, stitch exact seam trapezoids with band `k-1` in a streaming 1-row boundary buffer, and compress/write band `k` to disk.
   - **Double-buffered async pipeline**: NVMe/nvCOMP decode band `k+1` || GPU compute band `k` || nvCOMP encode/write band `k-1`.
3. **Out-of-Core PNUM / Topologicals / CONNECT / Predicates (64-bit indexed throughout)**:
   - All trapezoid/polygon indices use 64-bit `int64_t` (`db/trap_out.cpp` upgraded from 32-bit `int` to support `> 2^31 - 1` trapezoids).
   - Pass 1 (per band, streaming): local PNUM + local seam-edge table at `y = y_hi`, plus additive per-polygon summaries (`area2`, `perim`, `bbox`, local convex hull).
   - Seam Resolve (host/GPU, tiny): union-find across `M-1` band seams (`O(perimeter)` rather than `O(area)`), merging additive summaries and convex hulls for multi-band polygons.
   - Pass 2 (per band, streaming): relabel local polygon IDs to canonical global IDs and evaluate FASCL / topological / local polygon predicates; polygons spanning multiple bands needing full-outline predicates (`NOTCH`, `ENCLOSE_RECTANGLE`) are streamed into a small multi-band side-pass.

---

## 6. Cross-Compiler Performance Discipline (`ifx` vs `nvfortran`)

- **Intel `ifx` polymorphism hazard**: Never use `class(...)`, type-bound procedures on concrete types, or derived types with `allocatable` components inside OpenMP hot loops (`ifx` emits static global RTTI/descriptor writes causing L1 cache-line ping-pong across Xeon cores; see commits `55b8c2f`, `7138cb2`, and `AGENTS.md`). All `trap_*.f90` modules use pure POD/SoA `type(...)` arrays.
- **`nvfortran` 26.1 workarounds**: Avoid `associate` blocks inside `recursive` functions and pass assumed-size `ids(*)` instead of assumed-shape `ids(:)` in recursive FASCL evaluators (`fascl.f90`).
