# julia/ — photonic layout generation and EM simulation for MAGPARSER

Two Julia packages, sharing one project environment in this directory:

| package | what it does |
|---|---|
| `MagPhotonics/` | Parameterised photonic layout (PCells) on all-angle geometry, ports, circuit composition and netlists, GDS/OASIS output, KLayout validation, ccall bindings to the MAGPARSER C ABI (`src/db/pic_api.h`). |
| `MagFDTD/` | Native Yee FDTD (2D, 2.5D effective-index, x–z cross-section, full 3D) on KernelAbstractions (CUDA on the GB10, or CPU). It has CPML, Kottke subpixel smoothing, eigenmode sources, DFT mode/flux monitors, and finite-difference mode solvers. A MEEP connector runs the same `SimSpec` in MEEP for validation. |

```
julia/
  Project.toml            # environment: MagPhotonics, MagFDTD (dev'd), CUDA, KernelAbstractions
  MagPhotonics/           # src/, test/, scripts/kl_check.py (KLayout macro)
  MagFDTD/                # src/, test/
  bench/                  # validation + speed benchmarks vs MEEP (results in bench/runs/)
  tools/memguard.sh       # run a command, kill its process group if MemAvailable < N GB
```

## Setup

```bash
cd julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test("MagPhotonics"); Pkg.test("MagFDTD")'
```

Optional components, all auto-detected:
* **KLayout** (`klayout` on PATH or `$KLAYOUT`, Python macros) for ground-truth checks.
* **MAGPARSER C library**: `$MAGPIC_LIB`, else `src/libmagpic.so` (build with
  `make -f Makefile.nvf libmagpic.so` from `src/`), else `src/db/liblayoutdb.so`.
  It provides `ldb_ow_*` for OASIS output, `mpr_*` for region Booleans, sizing, exact
  `mpr_write`, and `pic_check` / `pic_xsect` for width/space checks and cross-sections.
* **MEEP**: a private conda env at `/scratch1/skoranne/PNR_EXPERIMENT/pic_curvilinear/envs/meep`
  (pymeep 1.36 nompi, conda-forge, linux-aarch64), or `$MEEP_PYTHON`.
* **CUDA.jl** for the GPU backend. On the GB10 (sm_121) CUDA.jl 6 works out of the box.

On the shared GB10, wrap big runs as `tools/memguard.sh 25 -- julia --project=. bench/...`.
GPU memory comes out of system RAM and does not show in RSS, so the guard watches
`MemAvailable`, not RSS.

## MagPhotonics

### Geometry model
* Shapes are built in Float64 µm. They are snapped **once**, on flatten/export, to the Int64 dbu
  grid (default 1 nm) with round-half-away. Points shared by abutting parts therefore snap
  identically, and ports chain without gaps.
* `Polygon(outer, holes)`: outer ring CCW, holes CW, no repeated closing point. `Layer(l, dt)`.
* `to_rings` produces exactly the C ABI ring layout: `nr`, 0-based `off[nr+1]`, `x[]`, `y[]`.
* After snapping, rings are cleaned. Duplicates, exact-collinear vertices and zero-width spikes are
  removed using int128 cross products. `self_intersections` is an exact sweep check, `keyhole`
  bridges holes for GDS, and `validate(c)` reports non-simple rings, the minimum edge and area per layer.

### Paths and discretisation
`Path` holds clothoid segments: `straight!`, `arc!`, `euler!` (Euler/clothoid; effective-radius or
minimum-radius parametrisation, partial fraction `pfrac`), `sbend!` (`:circular | :cosine | :euler`),
`param!` (any C1 curve) and `waypoint_path` (filleted polyline). Edges are sampled adaptively, so
every offset curve deviates from its chords by at most `tol` (default 1 nm sagitta). Segment junctions
are always vertices. Offsets larger than the local bend radius are rejected, because they would make
an edge self-intersect. Width profiles are arbitrary functions `w(s)`.

### PCells
Each PCell has a typed `Base.@kwdef` parameter struct with defaults, `check()` validation
(`ArgumentError`), deterministic output (byte-identical GDS), a cell name derived from its
parameters, named ports, and an `XSection`/`LayerStack`.

| PCell | constructor | ports |
|---|---|---|
| straight | `straight(length=, width=, xs=)` | o1, o2 |
| bend (circular / Euler) | `bend(radius=, angle=, kind=:circular\|:euler, pfrac=)`, `euler_bend(...)` | o1, o2 |
| S-bend | `sbend(length=, offset=, kind=:circular\|:cosine\|:euler)` | o1, o2 |
| arbitrary path | `path_waveguide(path; width_fn=s->...)` | o1, o2 |
| taper | `taper(width1=, width2=, length= or angle=, profile=:linear\|:parabolic\|:exponential)` | o1, o2 |
| ring / racetrack | `ring(radius=, gap=, coupling_length=, coupler=:point\|:pulley, pulley_angle=, add_drop=)` | o1 in, o2 through, o3 add, o4 drop |
| coupled rings (CROW) | `coupled_rings(n=, gap_bus=, gap_ring=)` | o1..o4 |
| directional coupler | `directional_coupler(gap=, length=, port_pitch=)` | o1..o4 |
| MMI 1x2 / 2x2 | `mmi(n_in=, n_out=, body_width=, body_length=, ...)` | o1.. |
| Y-branch | `ybranch(...)` | o1, o2, o3 |
| MZI (composed) | `mzi(splitter=:mmi\|:ybranch, delta_length=, bend_kind=)` | o1, o2 |
| grating (uniform / apodized) | `grating_coupler(uniform_grating(period=, ff=, n=))`, `GratingParams(periods=, fill_factors=)` with `apodized_teeth(n; ff_start, ff_end)` | o1, fiber |
| focusing grating | `focusing_grating(opening_angle=, start_radius=, periods=, fill_factors=)` | o1, fiber |

Grating teeth are trenches on the shallow-etch layer (`LAYER_FC`, 3/0) over the core (`LAYER_WG`,
1/0). Periods come from `grating_period(λ, θ, ff; stack)`: the Bragg condition with per-tooth
effective indices from the exact slab dispersion relation (`slab_neff`, `stack_neffs`). Focusing
teeth are confocal ellipses r = q/(1 − e cos φ), e = n_clad sin θ / n_eff, with the focus at the
taper apex.

Layer stack: `SOI220()` has a Si substrate, 2 µm BOX, 220 nm Si core (1/0), 90 nm rib slab (2/0),
70 nm shallow etch (3/0) and oxide cladding. Cross-sections are `strip()` and `rib()`.

### Composition, ports and netlists
```julia
c = Component("my_mzi")
place!(c, mmi(), "split")
connect!(c, waveguide(path), "arm", "o1" => ("split", "o2"))   # aligns o1 onto split.o2
connect!(c, mmi(), "comb", "o2" => ("arm", "o2"); mirror=true)
expose_port!(c, "split", "o1", "in")
check_netlist(c)   # position / angle / width consistency of every connection
netlist(c)         # instances, connections, external ports
```
Ports carry position, outward angle (any angle), width, layer and cross-section name.
`Transform`s are any-angle rotation plus mirror plus translation, and they compose (`∘`).

### Output and validation
* `write_gds(path, c)`: pure Julia, flat, keyholed holes, port TEXT labels. `read_gds` reads back.
* `write_oasis(path, c)`: via the repo C++ writer. With `libmagpic.so`, each layer is merged and
  written exactly through `mpr_write` (holes kept).
* `klayout_check(file; other=)` runs KLayout and reports, per layer, exact 2×area, merged area,
  strange (self-overlapping) polygons, slivers (projection width check < 5 dbu, corners ≥ 80°
  ignored), and the XOR against another file.
* C API: `Region(polys)`, `|`, `&`, `-`, `xor`, `region_size`, `region_area`, `region_polygons`,
  `pic_check(kind, A, B, limit)`, `pic_xsect`.

## MagFDTD

Units follow MEEP: µm, c = 1, f = 1/λ.

```julia
using MagPhotonics, MagFDTD, CUDA
pl, n = planar_eim(ring(radius=5, gap=0.15))            # 2.5D effective-index map from the PCell
spec = SimSpec(structure=pl, xr=(-8,8), yr=(-7.5,6.5), resolution=40, dpml=1,
               fcen=0.645, df=0.05, nfreq=401, pol=:TE,
               source_x=-6.5, mode_x=[-6.0, 6.5], decay_x=6.5, decay_by=1e-5)
r  = run_fdtd(spec; backend=CUDABackend())               # or CPU()
rm = run_meep(spec)                                      # same spec in MEEP
T  = transmission(r); dips = find_dips(freqs(spec), T); fsr(dips)
```

* **Structures**: `planar_eim` (2.5D: core, slab and shallow-etch regions get their vertical slab
  n_eff), `planar_xz` (side view along a cut line, with substrate/BOX/core/etch/cladding),
  `stacked_3d` (exact vertical-sidewall 3D).
* **Grid / smoothing**: scanline rasterisation (holes respected) supersampled ×8. Every E component
  gets a Kottke diagonal average 1/ε_ii = n_i²⟨1/ε⟩ + (1−n_i²)/⟨ε⟩ over its own Yee cell. In 3D this
  is exact per z-slab, because the sidewalls are vertical.
* **Solver**: one 3D Yee kernel pair (`_update_H!`, `_update_E!`), used for 2D with nz = 1 and
  ∂z = 0. Float32 fields, CPML (σ graded m = 3, α for low frequencies) folded into the
  kernels, FP64 DFT accumulators.
* **Sources**: eigenmode source by the equivalence principle (J = x̂×H, M = −x̂×E, with M split over
  the two adjacent H planes). The mode comes from a solver run on the FDTD's own ε at the source
  plane. Use `mode_yspan` / `mode_zspan` to exclude substrate modes.
* **Mode solvers**: 1D TE (Hz, E in plane) and TM (Ez) on Yee positions, exact against the analytic
  slab. 2D semi-vectorial quasi-TE (Ey major) uses sparse shift-invert.
* **Monitors**: x- and y-normal DFT planes, `mode_coefficients` (MEEP a± convention), `flux`, and
  `gaussian_overlap` (tilted fibre beam) for grating efficiency.
* **MEEP connector**: `meep_script(spec)` produces a self-contained Python script with prisms in
  painter order, `EigenModeSource`, mode monitors and DFT lines. `run_meep` runs it under memguard
  with ≤ 8 OpenMP threads and parses the result into the same `SimResult`.

## Tests

* `Pkg.test("MagPhotonics")`: 338 tests. They cover geometry predicates, keyholes, transforms,
  path sagitta bounds, Euler/S-bend end points, taper angle bounds and parameter validation.
  Every PCell must be simple, have edges ≥ 1 dbu, a consistent netlist, unique ports and
  byte-identical regeneration. Analytic checks cover ring area, MZI ΔL and grating trench
  positions. GDS read-back must match exactly. KLayout must report exact 2×area per layer,
  0 strange polygons and 0 slivers. OASIS via the C API must XOR to 0 against the GDS. The
  `mpr_*` region ops and the `pic_check` gap/width checks are exercised too.
* `Pkg.test("MagFDTD")`: 21 tests. Subpixel area is checked, and holes must be respected. The
  1D mode solvers must match the exact slab to 1e-3, and the 3D quasi-TE n_eff must fall in
  range. A 2D straight waveguide must have T = 1 ± 2e-3, R < 1e-3, and flux equal to mode power,
  for both polarisations. The spectral helpers are tested, CUDA must match CPU, and the MEEP
  connector is checked: script content, T, and propagated n_eff against native.

## Validation and speed (details: `bench/RESULTS.md`)

| check | native (GB10 GPU) | MEEP 1.36 (8 thr) / analytic |
|---|---|---|
| 2D straight wg: T, n_eff | T = 1.0000 ± 1e-5; mode n_eff 2.49312 (res 50) | exact slab 2.49317; MEEP T = 0.9998–1.0002 |
| 3D SOI strip 500×220: T, propagated n_eff | T = 1.001–1.006; 2.4578 | T = 0.9999–1.0007; 2.4639 (0.25%) |
| ring R = 5 µm, FSR | 0.010041 µm⁻¹ (res 40), 0.010087 (res 60) | MEEP 0.010062 / 0.010089 (ratio 0.998 / 0.9998); analytic 0.010131 (−0.9% → −0.3% with resolution) |
| ring resonances | 1591.20 nm … (res 40), converging to about 1588.9 | MEEP 1594.25 … (res 40), converging to about 1590.0 (0.07%) |
| ring Q | 8.0k–12.6k | 7.4k–11.8k (within 8%) |
| grating η peak | 0.5535 (−2.57 dB) at 1551.8 nm | 0.5588 (−2.53 dB) at 1552.6 nm; max abs(Δη) = 0.010 |
| speed-up vs MEEP | 2D ring 9.2×, grating 5.6×, 3D 20.7× | |
| raw throughput | GPU 2.5 G (2D) / 2.2 G (3D) cell/s; CPU 8 thr 0.63 / 1.04 G | MEEP 0.3–0.48 G (2D), 0.065 G (3D) |

## Deferred / known limitations

* **Full-vector mode solver.** 3D sources and overlaps use a semi-vectorial quasi-TE mode.
  Its n_eff over-estimates by about 2% for 220 nm SOI, so 3D T reads about 0.5% high, although
  the FDTD propagation itself matches MEEP to 0.25%. A full-vector (Ex, Ey or Hx, Hy) FD solver is
  the next step, and the cross-section mode-solver design is being developed in src/ by the C++ agent.
* **3D ring and 3D grating validation.** Both run on the GPU in minutes, but MEEP 3D at 64
  Mcell/s would need hours per case on 8 threads, so they were not cross-checked.
* **Decay-based stopping** (`decay_x`) uses the plane maximum of the fields. A static residual
  left by the truncated Gaussian sets a floor of about 1e-5. For high-Q devices use a fixed
  `until` plus `probe` / `harminv`, as `validate_ring2d.jl` does.
* **PythonCall** is not used. The MEEP connector writes a self-contained script and parses its
  text output, which keeps Julia and conda isolated. MEEP geometry approximates `only_over`
  etches by plain painting, which is exact for the PCells here because the trenches lie inside
  the core. Holes are exported as keyholed prisms.
* **Hierarchical GDS/OASIS output** (cell references) is not written. Output is flattened and
  snapped once. The C ABI's `ldb_ow_placement` could add references for 90° multiples.
* **Dispersion.** Materials have constant indices. `index(m, λ)` is the hook for Sellmeier models.
* **Routing.** PCell ports use the C ABI `pic_port` convention (angle points out, width in µm),
  so `pic_router_*` from libmagpic.so can route between them. A Julia wrapper for the router is
  not written yet.
