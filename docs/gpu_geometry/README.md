# GPU-Accelerated Computational Geometry Engine

This document describes the GPU-accelerated computational geometry architecture added to MAGPARSER and `liblayoutdb` across all three layout geometry domains: **Manhattan flat layout ops**, **Any-Angle exact 128-bit trapezoids**, and **Curvilinear NURBS/Bezier shapes**.

All measurements below were taken on an NVIDIA Grace Blackwell **GB10 (`sm_121`, 48 SMs, 121 GB coherent LPDDR5X unified memory, 20-core ARM Grace CPU)** host (`spark-bc08.local`) running NVIDIA HPC SDK (`nvfortran 26.1` + CUDA 13 `nvcc`).

---

## 1. Fortran-First Architectural Principle

> **Design rule**: Implement GPU acceleration in **pure Fortran (`!$omp target` / `!$omp declare target`)** reusing the existing exact Fortran math modules whenever performance and memory allow; use **CUDA C++** only when there is a clear architectural, performance, or memory necessity.

| Domain | Implementation | Files | Rationale |
|---|---|---|---|
| **Any-Angle Exact 128-bit (`TrapPNum`)** | **Pure Fortran `!$omp target`** + existing CUB scan/sort/runs in `gpu_morton.cu` | [trap_pnum.f90](../../src/trap_pnum.f90), [trapezoid.f90](../../src/trapezoid.f90) | Single-source reuse of exact 128-bit `WideIntModule` + `TrapezoidModule`. Outperformed an experimental CUDA C++ `trap_gpu.cu` (**12.9–16.0 ms** vs 14.6 ms on 356,400 traps; **4.2×–11.3×** vs 20-core CPU), bit-for-bit identical (`anom=0`). |
| **Curvilinear NURBS / Bezier** | **Pure Fortran `!$omp target`** + 2 small CUB sort wrappers in `gpu_morton.cu` | [nurbs_curve.f90](../../src/nurbs_curve.f90), [nurbs_bool.f90](../../src/nurbs_bool.f90), [gpu_morton.cu](../../src/gpu_morton.cu) | Single-source reuse of `NurbsCurveModule` (iterative Bezier intersection with exact convex-hull shared-endpoint & separating-axis pruning + Gauss-Legendre 16-pt curved area). **33× faster** than baseline CPU and **7× faster** than legacy CUDA C++ `nurbs_gpu.cu` on 8×8 C2 Persian rose GROW (`rel_err = 1.64E-13`). |
| **Manhattan Flat Engine (`src/db/`)** | **CUDA C++** (auto-detected via `cuda_geom.mk`; CPU stub when CUDA absent or `GPU_FLAT=0`) | [gpu_flat_kernel.cu](../../src/db/gpu_flat_kernel.cu), [gpu_flat_dev.cuh](../../src/db/gpu_flat_dev.cuh), [gpu_flat_kernel.hpp](../../src/db/gpu_flat_kernel.hpp), [gpu_flat_kernel_stub.cpp](../../src/db/gpu_flat_kernel_stub.cpp), [cuda_geom.mk](../../src/db/cuda_geom.mk) | `src/db/flat_kernel.cpp`, `box_select.cpp`, and `hier_group_rebuild.cpp` are C++17 shared with standalone C++ tools (`db_hierbool`, `db_drc`, `db_metalfill`, `liblayoutdb.so`). Requires persistent `FlatMerged::gpu` device residency, CUB `DeviceRadixSort`/`DeviceSelect`/`DeviceScan`, warp-ballot shared-memory strip sweep (`__ballot_sync`), `DevPool` scratch allocator, and double-buffered pinned D2H staging (`PinnedStage`). |

---

## 2. Key Technical Designs & GB10 Unified-Memory Lessons

### 2.1 Coherent Memory & Linux Lazy-Page-Fault Law on GB10
On Linux aarch64 GB10 (coherent unified memory with `cudaDevAttrPageableMemoryAccess = 1`), transferring device buffers into freshly allocated, untouched host memory (`Raw<T>`, Fortran `allocate(...)`) triggers serial kernel page faults at **~0.1 GB/s**:
- **CUDA C++ (`src/db/gpu_flat_dev.cuh`)**: `PinnedStage::fast_d2h` streams through two 16 MB `cudaHostAlloc` pinned staging buffers overlapped with multi-threaded host `memcpy` stripes, raising sustained D2H throughput from **0.1 GB/s -> 29–57 GB/s** (`nsys`-verified).
- **Pure-Fortran OpenMP GPU (`src/trap_pnum.f90`, `src/nurbs_bool.f90`)**: Before `!$omp target update from(...)`, an OpenMP parallel stride loop touches 1 element per 4 KB page of newly allocated host output arrays (`do i = 1, n, stride; a(i) = 0; end do`), raising OpenMP D2H from **0.1 GB/s -> 36 GB/s** (eliminating a 47.7 ms page-fault stall on 4.5 MB).

### 2.2 Manhattan Flat CUDA Engine (`src/db/gpu_flat_kernel.cu`)
Wired transparently into [flat_kernel.cpp](../../src/db/flat_kernel.cpp), [box_select.cpp](../../src/db/box_select.cpp), [hier_group_rebuild.cpp](../../src/db/hier_group_rebuild.cpp), and [hierbool_lib.cpp](../../src/db/hierbool_lib.cpp):
- **Persistent GPU-resident layer shadows (`FlatMerged::gpu`)**: `gpu_merge_layer` performs GPU valid-filtering, 2-pass CUB `DeviceRadixSort` + dedup, GPU spatial grid build, lock-free GPU Union-Find PNUM, bucketed per-polygon canonical merge (`k_merge_bucket1` <=32 boxes in registers, `k_merge_bucket2` 33–512 boxes via 512-bit `__ballot_sync` shared-memory sweep, `gpu_merge_giant_poly` banded Y-merge for giant power nets), and retains `box`, `off`, `mark`, `grid_off`, `grid_idx` on device under an LRU-bounded `ResidentTracker` so subsequent operations incur **zero H2D upload**.
- **2D-tiled wide straps & 3-tier `OP_NOT`**:
  - `OP_AND` splits wide horizontal/vertical power rails (`nc > 128`) into 32-cell `WideTileTask` tiles saturating all SMs.
  - `OP_NOT` (also powering `OP_OR` and `OP_XOR`) uses a 3-tier dispatch:
    1. `k_not_fast_pass1` + `k_not_emit_fast`: **0 bytes local memory**, pure registers, early full-cover exit, and zero grid queries on Pass 2 for all 0-hit and 1-hit boxes.
    2. `k_not_med_pass1/2`: compacted L1-friendly 16-hit sweep for medium boxes.
    3. `k_not_warp128`: **1 warp (32 threads) per wide/17–126-hit routing wire**, 6 KB shared memory (up to 16 concurrent blocks/SM), register-preloaded Y-intervals, and **zero `__syncthreads()`** in the sweep loop (`4 × __ballot_sync`).
- **Full operator coverage**: `merge_layer`, `Grid::build`, Booleans (`AND`/`OR`/`XOR`/`NOT`), morphology (`GROW`, `SHRINK`), polygon & edge DE-9IM selectors (`POLY_INTERACT`, `POLY_INSIDE`, `POLY_CONTAINS`, `POLY_OVERLAPS`, `POLY_TOUCH`, `POLY_MEET`, `POLY_CUT`, `POLY_EQUAL`, `POLY_COVERS`, `POLY_COVEREDBY`, `POLY_OUTSIDE`, `POLY_DISJOINT`, `*_EDGE`), unary predicates (`POLY_AREA`, `POLY_PERIMETER`, `POLY_RECT`, `POLY_BBOX_*`), dimensional DRC (`DIM_WIDTH`, `DIM_SPACE`, `DIM_ENCLOSURE`), box-level selectors (`box_select.cpp`), and tiled CMP density (`flat_density`).
- **Adaptive host/flat-kernel cache sizing (`src/db/hierbool_lib.cpp`)**: `HIERBOOL_FLAT_CACHE_MB` scales up to `7168 MB` on high-RAM hosts (`avail / 14`, staying `3072 MB` on <=42 GB hosts), and `SIZE` (which has no hierarchical plan) raises `HIERBOOL_KERNEL_MAX` to `250M` boxes when GPU is available (strictly guarded by `100*(fa+fb) <= avail/2`) while keeping highly shared `DIM_*`/`POLY_*` operations on the hierarchical engine.

### 2.3 Pure-Fortran OpenMP GPU Any-Angle & Curvilinear Engines
- **`TrapPNum` (`src/trap_pnum.f90` + `src/trapezoid.f90`)**: Marked `frac_acc_add`, `frac_acc_final`, and `slope_key` as `!$omp declare target`. `trap_pnum_gpu` runs exact 128-bit `WideIntModule` trapezoid edge-contact detection, Shiloach-Vishkin GPU Union-Find, CUB radix-sort/scan/runs, and exact 128-bit per-polygon `area2` accumulation on device.
- **NURBS/Bezier (`src/nurbs_curve.f90` + `src/nurbs_bool.f90`)**: Converted `bez_intersect` to an iterative 64-entry stack (no recursion on GPU) with exact **convex-hull shared-endpoint separation** and **separating-axis pruning** plus a **5-point exact y-monotone coincident-curve fast-path** (accelerating both CPU and GPU Fortran and cutting output trap fragmentation 3×–9×). `nurbs_curved_boolean_omp_gpu`, `nurbs_build_collar_omp_gpu`, and `nurbs_curved_area_gpu` execute end-to-end on GPU via `!$omp target teams distribute parallel do`, using scalar `gl16_node` to avoid `nvfortran` static array parameter symbols (`$ac`).

---

## 3. Build & Runtime Environment Variables

### Build
- **NVIDIA GPU host (`Makefile.nvf`)**: `GPU_FLAT=1` is auto-detected by [src/db/cuda_geom.mk](../../src/db/cuda_geom.mk) whenever `nvcc`, `cuda_runtime.h`, and `cub/cub.cuh` exist (`GPU=0` or `GPU_FLAT=0` builds the CPU stub `gpu_flat_kernel_stub.o`).
- **CPU-only hosts (`Makefile.ifx`, `Makefile.gfortran`, `Makefile.mac`)**: Pass `GPU_FLAT=0` to `make -C db` so `liblayoutdb.a` compiles `gpu_flat_kernel_stub.o` with zero CUDA dependencies. `db/.build_config` records the compilers and flags of the objects: a build with others (GPU on or off, nvCOMP, `CXXFLAGS`) compiles them again, so `liblayoutdb.a` never keeps the engine of an earlier build.

### Runtime Controls
| Variable | Default | Purpose |
|---|---|---|
| `MAGPARSER_GPU_FLAT` | `1` (when compiled with CUDA) | Set `0` to disable CUDA Manhattan flat engine |
| `MAGPARSER_GPU_FLAT_MIN` | `65536` | Minimum box count to dispatch to GPU flat engine (`1` forces GPU in unit tests) |
| `MAGPARSER_GPU_FLAT_RESIDENT` | `1` | Set `0` to disable persistent `FlatMerged::gpu` device shadow caching |
| `MAGPARSER_GPU_FLAT_CACHE_MB` | `7168` | Resident GPU shadow cache budget (MB, LRU-evicted) |
| `MAGPARSER_GPU_SCRATCH_MB` | `4096` | `DevPool` scratch buffer pool cap (MB) |
| `MAGPARSER_GPU_FLAT_VERBOSE` | unset | Print per-stage GPU merge and tier statistics |
| `MAGPARSER_TRAP_GPU` | `1` (on offload build) | Set `0` to force CPU `TrapPNum` |
| `MAGPARSER_TRAP_GPU_MIN` | `4096` | Minimum trapezoid count for GPU `TrapPNum` |
| `MAGPARSER_NURBS_GPU` | `1` (on offload build) | Set `0` to force CPU NURBS boolean/collar/area |

---

## 4. Verification Matrix (Zero Regressions, Exact Parity)

| Test Suite | Command | Result |
|---|---|---|
| Manhattan randomized & giant-polygon parity | `MAGPARSER_GPU_FLAT=1 MAGPARSER_GPU_FLAT_MIN=1 ./db/test_hier_flat 1 4` | **PASS**: 1,042 checks, 887 with result, **0 failures** (incl. 243K-box giant polygons) |
| Manhattan 20-op GPU vs CPU parity (2M & 5M) | `./db/test_gpu_flat_kernel 5000000 42` | **PASS**: bit-identical output box counts & areas across all 20 ops (**fails=0**) |
| Manhattan GPU failures | `./db/test_gpu_flat_fault` | **PASS**: 23 ops, each CUDA check failed in turn and a kernel launch refused before each (2,238 faults); every failure noticed, the CPU's answer each time |
| Lookup grid of crowded cells | `./db/test_gpu_flat_fault grid` | **PASS**: 36,262,452 boxes, 70,756 cells of more than 2,048 boxes; same grid as the CPU, `compute-sanitizer --tool memcheck` clean |
| Hierarchical DB suites | `test_hier_topo`, `test_hier_dim`, `test_hier_min`, `test_hier_group_rebuild`, `test_flat_plan` | **ALL PASS** |
| Any-Angle exactness (GPU forced) | `MAGPARSER_TRAP_GPU=1 MAGPARSER_TRAP_GPU_MIN=1` on `test_trapmerge.exe` (3,000 cases), `test_trapbool.exe` (2,000 cases / 38,854 polys / 281,576 contacts), `test_trapmorph.exe`, `test_trapsr_gpu.exe` | **ALL PASS**, **0 failures** |
| Curvilinear NURBS & band-XOR identity | `test_nurbs.exe`, `test_ps_offset.exe`, `test_c2_nurbs.exe` (1,202 checks), `test_hobby.exe`, `test_morph_band_xor.exe` (12/12), `regress/morph_band_xor/run_morph_band_xor.sh` (5/5) | **ALL PASS** (C2 6-petal NURBS `rel=4.39E-08`, Rose 8×8 `rel=1.64E-13`) |
| Full-chip exactness (`SDT_16`, `MICROWATT`, `MW4x4`, `tiled_35m_pdn_lake`) | `MAGPARSER_LAYER_DIGEST=1` & per-op output box-count parity | **0/41** `SDT_16` mismatches, **0/82** `MICROWATT` digest mismatches, **0/41** `MW4x4` mismatches (exact `16 × 12,984,088 = 207,745,408` boxes on `li1_shrink_0p05`), **0/12** `tiled_35m_pdn_lake` mismatches |
| Fortran dependency graph & macOS CPU-stub build | `python3 src/tools/check_deps.py src`, `Makefile.mac`, `make -C src/db GPU_FLAT=0` | **0 missing edges**, all CPU-stub and `ifort` tests PASS |

---

## 5. Benchmarks & `nsys` GPU Utilization Profiles (NVIDIA GB10)

### 5.1 Full-Chip Real VLSI Decks (GPU vs 20-Core Grace CPU vs Davinci 1.4.0)

| Benchmark | Scale | Ops | MAGPARSER GPU | MAGPARSER 20-Core CPU | Davinci 1.4.0 | GPU vs CPU | GPU vs Davinci |
|---|---|---:|---:|---:|---:|---:|---:|
| **`SDT_16.oas`** | Standard-cell block | 41 | **0.81 s** (0.74 GB) | 1.17 s (0.68 GB) | 631.3 s | **1.44×** | **779×** |
| **`MICROWATT.oas`** | Full OpenPOWER SoC (~20M raw boxes) | 41 | **4.29 s** (1.07 GB) | 4.51 s (1.07 GB) | 404.0 s (35 ops) | **1.05×** (1.10× kernel; up to **8.0×**/op) | **94×** |
| **`MW4x4.oas`** | 4×4 MICROWATT array (**318M boxes**) | 41 | **82.22 s** (81.38 s ops) | 197.38 s ops (190.2 s wall) | OOM / timeout on 9/16 ops | **2.43×** (all 41/41 ops faster; up to **65.8×**) | **>100×** |
| **`tiled_35m_pdn_lake.oas`** | 1.2 GB 28×28 mm PDN lake (298.6M boxes) | 12 | **14.53 s** (4.5 GB) | 14.66 s (5.0 GB) | — | **1.01×** (1.52× on flat `m3_SPC`) | — |

Selected **`MW4x4.oas` (318M-box)** full-chip operation speedups (GPU vs 20-core CPU, 0 box-count mismatches):
- `met1_encl_via_0p055` (80.5M met1 vs 17.4M via): **0.05 s** vs 3.29 s (**65.8×**)
- `met2_encl_via_0p055` (30.0M met2 vs 17.4M via): **0.05 s** vs 1.04 s (**20.8×**)
- `met1_overlapping_via` (80.5M met1 vs 17.4M via): **0.40 s** vs 4.02 s (**10.1×**)
- `met1_width_0p14` (80.5M met1): **0.38 s** vs 2.85 s (**7.50×**)
- `li1_shrink_0p05` (162.5M -> 207.7M boxes): **9.32 s** vs 59.79 s (**6.42×**, 3.2 GB less peak HWM)
- `met2_overlapping_via`: **0.22 s** vs 1.33 s (**6.05×**)
- `met1_width_0p20` (80.5M -> 25.3M viols): **0.60 s** vs 3.30 s (**5.50×**)
- `met1_space_0p14`: **0.16 s** vs 0.64 s (**4.00×**)
- `met1_not_met2` (296.3M boxes): **2.34 s** vs 7.77 s (**3.32×**)
- `met1_xor_met2` (499.0M boxes): **4.06 s** vs 12.39 s (**3.05×**)
- `li1_or_met1` (318.0M boxes): **2.91 s** vs 7.36 s (**2.53×**)
- `li1_and_met1` (221.8M boxes): **6.52 s** vs 14.40 s (**2.21×**)

### 5.2 Synthetic 5M-Box Manhattan (`test_gpu_flat_kernel 5000000 42`: 8.75M -> 9.89M Canonical Boxes)

| Operation | Output Boxes | GPU (s) | 20-Core CPU (s) | Speedup |
|---|---:|---:|---:|---:|
| `merge_layer` (A + B) | 9,893,537 | **0.2059** | 0.2795 | **1.36×** |
| `flat_density` (201×201 tiles) | 40,401 tiles | **0.0015** | 0.0400 | **26.7×** |
| `INSIDE_EDGE` | 4,372,697 | **0.0227** | 0.1247 | **5.49×** |
| `POLY_INSIDE` | 31,671 | **0.0045** | 0.0200 | **4.44×** |
| `POLY_PERIM` | 3,315,451 | **0.0066** | 0.0180 | **2.73×** |
| `POLY_INTERACT` | 4,034,919 | **0.0082** | 0.0216 | **2.63×** |
| `box_select` (`INTERACT` + `NOT_INTERACT`) | 5,709,453 | **0.0174** | 0.0424 | **2.44×** |
| `POLY_OVERLAPS` | 3,964,558 | **0.0174** | 0.0319 | **1.83×** |
| `DIM_SPACE` | 1,809,279 | **0.0309** | 0.0533 | **1.72×** |
| `POLY_CONTAINS` | 394,343 | **0.0175** | 0.0274 | **1.57×** |
| `bool AND` | 3,648,355 | **0.0116** | 0.0171 | **1.47×** |
| `bool XOR` | 14,165,440 | **0.0380** | 0.0519 | **1.37×** |
| `DIM_ENCL` | 2,389,936 | **0.1283** | 0.1640 | **1.28×** |
| `DIM_WIDTH` | 2,010,880 | **0.0363** | 0.0460 | **1.27×** |
| **Total (all 20 ops + merge)** | — | **0.6600** | **1.0425** | **1.58×** (1.68× post-merge) |

### 5.3 Pure-Fortran OpenMP GPU Curvilinear & Any-Angle (`test_gpu_curvilinear_anyangle.exe`)

| Workload | Problem Size | Pure-Fortran GPU | 20-Core CPU | Speedup | Accuracy |
|---|---|---:|---:|---:|---|
| `TrapPNum 60×60` (128-bit exact) | 39,600 traps / 3,600 polys | **0.0033 s** | 0.0138 s | **4.22×** | `anom=0` (bit-exact) |
| `TrapPNum 180×180` (128-bit exact) | 356,400 traps / 32,400 polys | **0.0160 s** | 0.0919 s | **5.76×** (up to **11.3×**) | `anom=0` (bit-exact) |
| `NURBS 32×32 OR` (cubic Bezier) | 8,192 spans | **0.0184 s** | 0.0269 s | **1.46×** | `rel_err = 1.00E-14` |
| `NURBS Rose 8×8 GROW` (C2 rose) | 3,520 cubic C2 spans | **0.2007 s** | 0.4381 s (orig: 6.44 s) | **2.18×** (**32.1×** vs orig; **7×** vs CUDA `nurbs_gpu.cu`) | `rel_err = 1.64E-13` |

### 5.4 `nsys` GPU Compute Utilization Summary (`nsys profile --trace=cuda --stats=true`)

| Profiled Workload | GPU Kernel Compute | GPU MemOps | Compute Share | Sustained Transfer |
|---|---:|---:|---:|---|
| `test_gpu_flat_kernel 5000000 42` | 307.0 ms | 34.4 ms | **89.9%** | 56.7 GB/s D2H (1,627 MB), 56.0 GB/s H2D (176 MB) |
| Full-chip 41-op `MICROWATT.oas` | 1,142.0 ms | 292.2 ms | **79.6%** | 29.1 GB/s D2H (5,427 MB), 57.0 GB/s H2D (4,656 MB) |
| `test_gpu_curvilinear_anyangle.exe` (Fortran `!$omp target`) | 180.0 ms | 11.6 ms | **93.9%** | 45.3 GB/s H2D (122 MB), 13.1 GB/s D2H (110 MB) |
