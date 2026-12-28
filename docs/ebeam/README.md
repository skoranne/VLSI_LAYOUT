# Multibeam E-Beam Mask Writer (MAGPARSER db tool)

## Tool
`src/db/db_multibeam_writer.cpp` (`db_multibeam_writer`)

Input: single-layer mask OASIS/GDS (flat stream via `ldb_stream_boxes`, fallback `ldb_iterate_boxes_flat`).
Output: shot CSV, report, shot-map text dump (`*.shots.oasis.txt`).

## Flow
1. Load layer shapes (bbox + rectangles/polygons as boxes).
2. Rasterize to pixel grid (`pixel_nm`, dbu units).
3. 2-Gaussian PSF proximity/fog model (separable convolution):
   - short-range sigma (`sigma_short_nm`, forward scattering)
   - long-range sigma (`fog_sigma_um`, backscatter/fog/afterglow)
   - eta backscatter ratio
4. Dose correction: `dose = target * pattern / max(eps, exposure)` with fog subtraction term.
5. Dose quantization: linear DAC levels (`dac_bits`).
6. Fracture/schedule: pixel shots, frame assignment by `field_um` FOV, serpentine/meander ordering.
7. Time estimate: `time = total_charge / (current_nA*beams)`; also reports days.

## CLI
```bash
./db_multibeam_writer in.oas out.oas \
  [layer=L[/D]] [pixel_nm=20] [field_um=200] [dac_bits=16] \
  [beams=256] [current_nA=1.0] [dwell_ns=100] [dose_uC_cm2=100] \
  [fog_sigma_um=10] [eta=0.5] [passes=1] [mode=meander|raster] \
  [pec_mode=legacy|edge] [tiled=0|1] [dose_max=2.5] [eta_fog=0] [fog_sigma_mm=5] [dither=0|1] \
  [compact_oas=0|1] [no_csv=0|1] [threads=0] [stage_speed_mm_s=0] \
  [fracture=pixel|circle]   # circle mode keys: see "Circular shots" below
```

`pec_mode=legacy` drives the exposure of covered pixels to 1, `pec_mode=edge` that of the pattern edges to 0.5.

`tiled=1` writes field by field, for layouts over the 20M pixels of the default path:
- Both corrections work, each field with its surroundings (3 `sigma_long`, at most half a field).
- `dose_max` is the relative dose of the highest code, the same in every field (`dose_rel_full_scale` in the
  report). The correction stops there, so the reported residual is that of the doses written. Pixels at the
  limit are counted in `clamped_pixels`. Up to December 2026 doses were cut at 2.0 after the correction, so
  the codes of older files stand for 0..2.0, not 0..2.5.
- Fog (`eta_fog`) comes from the density of the fields: each polygon counts in every field for the area it
  has there (`fog_background_min`, `fog_background_max` in the report).
- The shots go to `OUT.shots.csv` as without `tiled=1`; pass `no_csv=1` on reticles.

Regression: `src/db/regressions/multibeam/run_multibeam_regression.sh` (`tiled_check.py` simulates the written
doses again).

## Report fields
- bbox/input rects/grid
- pixel/field/DAC/beams/passes/mode
- PSF sigmas, eta, dose min/max/target
- shots, frames
- total charge, beam current total, estimated time (s/days)
- fog correction, schedule, quantization
- shots CSV path

## GEANT4/G4CMP confirmation
`src/tsv/` GEANT4+G4CMP integration (arXiv:1403.4984v1; https://github.com/G4CMP/G4CMP.git) used for electron/phonon transport confirmation.

Demo (`/tmp/ebeam_g4cmp_sim.cpp`): 5 keV e- into PMMA/SiO2/Si stack, G4CMP Si lattice attached; records resist/substrate energy deposition and phonon boundary activity.

Evidence images:
- `/tmp/1_original_mask.png`
- `/tmp/2_mask_plus_fill.png`
- `/tmp/3_ebeam_shots_dose.png`
- `/tmp/4_post_geant4_g4cmp_sim.png`

## Build
```bash
cd src/db
g++ -O2 -std=c++17 -Wall -Wextra -I. -DLAYOUTDB_USE_ZLIB -fPIC \
  db_multibeam_writer.cpp liblayoutdb.a -lz -lpthread -lnvcomp -lcudart -o db_multibeam_writer
```

## Circular shots: CircleRule and CircleOpt (fracturing-aware curvilinear writing)

Method: Zhang, Zheng, Chen, Zhu, Xu, Yu, "Fracturing-aware Curvilinear ILT via Circular E-beam
Mask Writer", DAC 2024, doi:10.1145/3649329.3655926.  A circular-aperture writer exposes one disc
per shot, so a curvilinear mask needs far fewer shots than a VSB Manhattan fracture.

The default `fracture=pixel` path is unchanged: its output is byte-identical to master (checked by
`src/regress/ebeam_circle/legacy/check_legacy_identity.sh OLD_BINARY NEW_BINARY`).

### Method
- **CircleRule** (paper Alg. 1).  Zhang-Suen skeleton of every connected component; skeleton pixels
  are visited depth-first from an endpoint (any pixel for closed loops), and a shot is placed at
  every pixel whose DFS depth is a multiple of `m` (Alg. 1 lines 10-18).  At each sample the radius is chosen from the cover rate |C ∩ A| / |C|.  Alg. 1 as
  printed takes the first radius whose cover drops below I (`rule=paper`); we default to the
  largest r in [Rmin, Rmax] with cover ≥ I (`rule=largest`), which is what the text describes and
  gives a lower L2 on every test target (both readings are implemented and tested).
- **CircleOpt** (paper Sec. 3.3).  Each shot is (x, y, r, q).  Positions and radii are snapped to
  the writer address grid with a straight-through estimator (eqs. 7-9), the disc is rendered with a
  sigmoid window of steepness α (eq. 10), shots are combined with max (eq. 11) and passed through
  the e-beam forward model below.  The loss is the L2 of the nominal print plus the PV band
  (dose ±δ, blur ±δ corners, eq. 16) plus γ Σ|q| (eq. 17).  Gradients are hand-written (eqs. 12-14,
  routed to the argmax shot only), and the unit tests check them against finite differences.
  Eq. (13) of the paper has a typo: it repeats the y-gradient where the r-gradient of eq. (14) is
  meant.  Adam is used, shots with q ≤ 0.5 are removed, and the survivors are polished with q
  fixed at 1.  The optimiser starts from a CircleRule run on the dose-pre-corrected (PEC) target
  (`--init pec`, the default) or from plain CircleRule (`--init rule`).
- **Extensions (not in the paper)**:
  - `combine=sum` (overlapping shots add dose, for a writer that exposes each shot separately);
  - a soft MRC penalty λ·g·(s−g) on near-touching shot pairs (on by default in the driver);
  - a hard MRC repair after optimisation that grows, shrinks or drops the smaller shot of any
    unbridged pair whose gap is below the space rule.
- **Forward model.**  E = (G_f⊗D + η G_b⊗D)/(1+η) with separable Gaussians and the threshold
  0.5(1+η·ρ)/(1+η).  σ_f = √(σ_beam² + σ_mc²) = 10.35 nm, where σ_mc = 2.67 nm is calibrated
  from the Monte Carlo point spread (`ebeam_mc.jl`, `mc_point_psf`).
- **Metrics.**
  - L2: XOR area of the nominal print against the target;
  - PVB: area where the corners disagree;
  - EPE: at sampled boundary points, the violation limit is 5 nm;
  - MRC: minimum radius, space and neck.  A gap that a third shot covers is not a violation.
  - Write time: shots × settle time + area × dose / J for circles and for VSB rectangles.

### Parameters (defaults)
| param | meaning | default |
|---|---|---|
| m | skeleton sampling step | 48 nm (12 px) |
| Rmin, Rmax | radius range | 16 nm, 200 nm |
| I | cover-rate threshold (CircleRule) | 0.9 |
| α | sigmoid window steepness | 8 /px |
| γ | L1 sparsity weight on q | 3 nm² |
| step | Adam step on x, y, r (q: 0.02) | 0.1 px |
| iters / polish | main iterations / polish iterations | 200 / 60 |
| addr | writer address grid (STE) | 1 nm |
| pixel | simulation grid | 4 nm |
| mrc space / neck | MRC rules | 20 nm / 20 nm |
| settle, J, dose | write-time model | 50 ns, 800 A/cm², 100 µC/cm² |

### CLI
C++ writer (CircleRule; also writes a given shot list as OASIS CIRCLE records):
```bash
./db_multibeam_writer in.oas out.oas layer=L pixel_nm=4 fracture=circle \
  [circle_m_nm=48] [circle_rmin_nm=16] [circle_rmax_nm=200] [circle_cover=0.9] \
  [circle_rule=largest|paper] [circles_in=shots.csv] [mrc_space_nm=20] [mrc_neck_nm=20] \
  [shot_settle_ns=50] [current_density_A_cm2=800] [target_tsv=bitmap.tsv]
```
It writes `out.oas` with a cell `MBW_CIRCLES` that holds the CIRCLE records (datatype = round(255·q)).
It also writes `<out>.circles.csv` (`id,x_nm,y_nm,r_nm,dose_rel,x_dbu,y_dbu,r_dbu`) and a report
with these keys:
- `circles`, `vsb_rect_shots`, `pixel_row_runs`;
- `write_time_circle_s`, `write_time_vsb_s`;
- `target_px`, `union_px`, `xor_px`;
- `mrc_*` and `pass`.

Julia driver (CircleRule + CircleOpt + rect baselines, MC verification):
```bash
cd src/regress/ebeam_circle
julia --startup-file=no -t 5 circle_fracture.jl --target disc|ring|sbend|sraf|li1|all --out DIR
julia --startup-file=no -t 5 circle_fracture.jl --target-tsv bitmap.tsv --out DIR   # from the C++ tool
#   --m-nm --rmin-nm --rmax-nm --cover --rule  --alpha --gamma --step --iters --polish --addr-nm
#   --combine max|sum|both --init pec|rule --no-mrc-penalty --no-mc --e-per-px --writer BIN
```
Monte Carlo check of a shot list: `ebeam_mc.jl --shots shots.csv --target target.tsv` (see
`src/regress/ebeam_mc/README.md`).

### Tests and regression
- `julia test_circlefrac.jl` runs the unit tests (141).  They cover:
  - the skeleton, checked against an independent Zhang-Suen reference in `fixtures/`;
  - a disc fractures into 1 shot and a bar into about L/m shots;
  - STE and window gradients against finite differences, and the full CircleOpt gradient;
  - a monotone loss, sparsity, and MRC with its penalty and repair;
  - CSV, TSV and OASIS input and output.
- `julia mutations.jl --jobs 5` applies 14 deliberate bugs, and the unit tests must catch each one.
- `regress_circlefrac.jl` compares the five targets (disc, ring, S-bend, SRAF blob, SKY130 LI1
  patch) against the pinned metrics in `golden.toml`.  It also checks these invariants:
  - every circle shot list passes MRC;
  - MC agrees with the analytic model;
  - the C++ CircleRule matches the Julia one, and the C++ writer reproduces each shot list.

  It writes `results.md` and `regression_report.txt`.
- `run_circle_regression.sh [--quick] [--mutations] [--legacy-bin OLD]` runs all of the above,
  plus a gdstk read-back of the CIRCLE OASIS files.

### Results
Pixel 4 nm, σ_f 10.35 nm, η 0.5, dose ±5 %, blur ±10 %, EPE limit 5 nm; MC 400 e/px (CircleRule /
CircleOpt rows).  Full table incl. ablations (CircleRule paper reading, rule init, γ = 0): `results.md`
from `regress_circlefrac.jl`; pinned in `src/regress/ebeam_circle/golden.toml`.

| target | method | shots | L2 nm² | PVB nm² | EPE viol | write µs | MC L2 |
|---|---|---:|---:|---:|---:|---:|---:|
| disc | rect (VSB) | 35 | 0 | 768 | 0/34 | 6.12 | - |
| disc | rect+PEC (VSB) | 35 | 0 | 768 | 0/34 | 6.12 | - |
| disc | CircleRule | 1 | 2704 | 960 | 9/34 | 0.17 | 2704 |
| disc | CircleOpt | 1 | 384 | 768 | 0/34 | 0.17 | 512 |
| disc | CircleOpt (sum) | 1 | 128 | 1152 | 0/34 | 0.17 | 464 |
| ring | rect (VSB) | 118 | 128 | 2304 | 0/89 | 20.65 | - |
| ring | rect+PEC (VSB) | 138 | 0 | 1920 | 0/89 | 24.15 | - |
| ring | CircleRule | 21 | 10704 | 2320 | 48/89 | 3.67 | 10544 |
| ring | CircleOpt | 23 | 1440 | 2432 | 0/89 | 4.01 | 1920 |
| ring | CircleOpt (sum) | 22 | 816 | 2096 | 0/89 | 3.20 | 1248 |
| sbend | rect (VSB) | 80 | 288 | 1728 | 0/72 | 14.00 | - |
| sbend | rect+PEC (VSB) | 104 | 128 | 1408 | 0/72 | 18.20 | - |
| sbend | CircleRule | 14 | 10096 | 1600 | 45/72 | 2.45 | 10112 |
| sbend | CircleOpt | 14 | 1376 | 1792 | 1/72 | 2.44 | 1760 |
| sbend | CircleOpt (sum) | 14 | 656 | 2096 | 0/72 | 2.22 | 1216 |
| sraf | rect (VSB) | 12 | 608 | 320 | 1/23 | 2.10 | - |
| sraf | rect+PEC (VSB) | 10 | 256 | 480 | 0/23 | 1.75 | - |
| sraf | CircleRule | 4 | 2624 | 704 | 10/23 | 0.70 | 2608 |
| sraf | CircleOpt | 4 | 1312 | 608 | 4/23 | 0.70 | 1392 |
| sraf | CircleOpt (sum) | 4 | 896 | 1152 | 4/23 | 0.59 | 1136 |
| li1 | rect (VSB) | 6 | 1280 | 768 | 6/258 | 1.05 | - |
| li1 | rect+PEC (VSB) | 59 | 256 | 256 | 0/258 | 10.33 | - |
| li1 | CircleRule | 42 | 85584 | 6448 | 241/258 | 7.35 | 86976 |
| li1 | CircleOpt | 66 | 896 | 2560 | 1/258 | 11.52 | 2080 |
| li1 | CircleOpt (sum) | 40 | 45360 | 7136 | 85/258 | 6.11 | 46144 |

With about the same number of shots, CircleOpt has a lower L2 than CircleRule: 2x lower on sraf,
about 7x on disc, ring and S-bend, and 95x on li1.  On the ring and the S-bend it uses 5-6x fewer
shots than VSB, with a write time about 5x shorter, and has no more than one EPE violation.  The
SRAF blob is too small for that: CircleOpt uses 4 shots against 12 for VSB, but has 4 EPE
violations against 1.  All circle lists pass MRC; MC and C++
cross-checks agree on every row (274/274 regression checks against golden.toml).


### Limitations
- Circles lose to VSB rectangles on rectilinear layouts.  On the SKY130 LI1 patch, plain VSB uses
  6 shots, while CircleOpt needs about 66 to reach a similar L2, and its PVB is larger.  The method
  pays off on curvilinear targets.
- The hard MRC repair is greedy.  It is needed only by two ablation rows of the regression, sraf
  with rule init and li1 with γ = 0, and it costs L2 there: li1 γ = 0 goes from 992 to 2848 nm².
  The soft penalty is enough for the default settings.
- `combine=sum` works well on smooth shapes but poorly on LI1: overlapping shots add dose at
  corners and junctions.
- MC L2 on optimised lists sits above the analytic L2 because of shot noise.  It converges with
  more electrons (li1: 2080 at 400 e/px, 1024 at 1600 e/px, analytic 896), so the MC agreement test
  has a noise allowance.
- Build on macOS: master's db tools need
  `make db_multibeam_writer LDFLAGS="-lz -pthread -Wl,-U,_plc_signature -Wl,-U,_plc_decode_boxes_ccompat"`.
  The undefined weak symbols come from commit 2c7e48b, before this work.

## Virtual multi-column multibeam writer (`src/regress/ebeam_writer/`)
A parameterised (hypothetical) multi-column raster multibeam mask writer with MAPPER-class (5 keV)
and MBMW-class (50 keV) presets, run end to end on SKY130 met1 stepped onto a 6025 plate: hex
column lattice and frame assignment, data volume and rates, blanking schedule, write time, VSB
shot-count comparison (through this tool's `fracture=circle` rectangle count), layered-blank MC
PSFs (EUV and Cr/quartz, checked against GEANT4 11.2.2), shot / beamlet / placement noise,
resist and plate heating with a thermal throttle verdict, in-column sensor feed-forward limits,
and PEC by rules, iterative MC forward imaging and a U-Net surrogate.  `db_multibeam_writer` is
not modified (byte identity checked by `src/regress/ebeam_writer/legacy/check_legacy_tools.sh`).
Full write-up (design, physics, thermal verdict, sensors, PEC comparison, assumptions, how to run):
[`VIRTUAL_WRITER.md`](VIRTUAL_WRITER.md). Code-level detail: `src/regress/ebeam_writer/README.md`.
