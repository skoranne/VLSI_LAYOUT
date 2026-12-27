# 800 mm² Tight-Pitch BEOL Full-Loop Flow (MAGPARSER + OmniOpt ILT + Multibeam eBeam MDP)

End-to-end closed-loop computational-lithography and mask-data-preparation experiment on an **800 mm² reticle (`25 mm × 32 mm`)** populated with tight-pitch BEOL metal geometry (**IMEC P24: 24 nm wafer pitch / 12 nm CD**, 4× EUV mask scale).

## Pipeline Stages

1. **Stage 1 — MAGPARSER Classical Morphology Pre-Bias & C2 Curvilinear Conversion**
   - Exports the `360 × 360 nm` IMEC P24 wafer target crop (`32` stadium tracks, `12.0 nm` CD, `24.0 nm` pitch) via `stage2_ilt_ab.jl --export-target`.
   - Converts to OASIS at `0.1 nm` DBU (`db_dxf2oas --unit 0.001 --dbu 0.0001 --keyhole`).
   - Runs MAGPARSER (`var anyangle 1`) anisotropic rule-based morphology (`GROW 0.0035 0.0006 0.0035 0.0006` + `UNDEROVER 0.0015` + `OVERUNDER 0.0010`) to pre-compensate EUV line-end pullback (`+3.5 nm` along X) and CD print bias (`+0.6 nm` per side along Y) with zero bridging.
   - Fits smooth $C^2$ cubic B-splines (`C2CURVE.exe -tol 0.25 -round 25.0 -flat 0.5 -dbu 0.1`) and emits compact curvilinear `MULTIGON` OASIS + `.loops`.

2. **Stage 2 — OmniOpt MINSPM QUBO ILT/OPC A/B (`stage2_ilt_ab.jl`)**
   - Head-to-head A/B on 15-corner EUV process window (`focus = -40..+40 nm`, `dose = 0.95..1.05`, `K = 64` FP32, `dx = 0.5 nm`, `720 × 720` px) comparing:
     - `target` (raw target)
     - `magparser_c2_prebias` (Stage 1 output alone, `0 s` GPU)
     - `minspm_from_raw` (OmniOpt MINSPM QUBO ILT + SRAF + BridgeGuard from raw target)
     - `minspm_from_magparser_c2` (same MINSPM QUBO budget warm-started from Stage 1 C2 seed)
   - Exports winning curvilinear mask at wafer scale and 4× EUV mask scale (`1.44 × 1.44 µm`, `solved_ilt_4x.dxf`).

3. **Stage 3 — 800 mm² Reticle Assembly, Hierarchical MRC, Multibeam eBeam MDP & MVI v2**
   - `build_reticle_800mm2.cpp`: tiles the solved 4× curvilinear macro across `25 mm × 32 mm` (`800 mm²`, `380,880,000` macro instances via hierarchical OASIS `REPETITION` arrays: `RETICLE_TOP -> DIE_1MM (25×32) -> BLOCK_50UM (20×20) -> MACRO_1P44UM (34×35)`), plus top-level reticle fiducials and pellicle keepout (`2:0`) and a 4-frame (`40.32 × 40.32 µm`) multibeam swath.
   - Exact minimal-promotion hierarchical MRC (`db_hierbool --report`) directly on the `1.175 trillion` flat-box reticle without flattening (`INTERACT` vs keepout/fiducials, `WIDTH 20 nm`, `SPACE 20 nm`).
   - Tiled multibeam eBeam MDP (`db_multibeam_writer` with `tiled=1 pec_mode=edge eta_fog=0.03 dither=1 dac_bits=4 compact_oas=1`) generating 15 dose-class OASIS layers (`9000/1..15`) with independent CBLOCKs, indexed and verified by TB-scale `MAGVIEWER` v2 sidecar (`db_mvi build` / `db_mvi check`, `MVIDX02`).
   - `stage3_ebeam_mdp.jl`: 50 keV EUV relativistic-Bethe + Browning–Czyzewski Mott MC (`:rel_mott`), CUDA GPU MC (`ebeam_mc_gpu.jl`, `500k e-`), 800 mm² reticle column-fog map (`σ_fog = 5 mm, η_fog = 0.03`), fog+backscatter PEC (`smooth_voronoi=true`), 4-bit multi-pass Sigma-Delta Floyd–Steinberg blanking, closed-loop real-time BSE sensor feedback under `+5%` drift, and nonlinear Rosenthal thermal throttling.

## Running

```bash
# On GPU host (coordinates GPU access via ~/omniopt_litho/gq2.sh):
bash src/regress/beol_reticle_800mm2/run_800mm2_full_loop.sh /tmp/beol_800mm2_out src ~/omniopt_litho gpu

# CPU-only mode:
bash src/regress/beol_reticle_800mm2/run_800mm2_full_loop.sh /tmp/beol_800mm2_out src ~/omniopt_litho cpu
```

## Measured Results (NVIDIA GB10, `nvfortran GPU=1`, `NVCOMP=1`)

### Stage 1 + Stage 2 A/B Scorecard (IMEC P24: 24 nm pitch / 12 nm CD)

| Metric | `target` | `magparser_c2_prebias` (`0.59 s` CPU) | `minspm_from_raw` | `minspm_from_magparser_c2` |
|---|---:|---:|---:|---:|
| GPU ILT Runtime (s) | 0.0 | **0.0** | 688.2 | **455.5** (`1.51×` faster) |
| Final QUBO Objective $f$ | $3.99\times 10^7$ | $1.83\times 10^7$ | $7.14\times 10^6$ | **$3.52\times 10^6$** (`2.03×` lower) |
| EPE rms / p99 / max (nm) | 2.980 / 7.70 / 8.35 | **0.831 / 1.82 / 2.37** | 1.098 / 3.04 / 3.51 | **0.685 / 1.55 / 1.89** |
| EPE ≤ 1 nm (nominal) | 47.2% | **75.1%** | 65.4% | **90.6%** |
| MEEF med / p95 [1-px] | 2.73 / 5.49 | **1.63 / 2.61** | 1.80 / 3.14 | **1.74 / 2.86** |
| MEEF med / p95 [logit] | 3.88 / 8.04 | **1.98 / 3.73** | 2.28 / 3.58 | **2.20 / 3.46** |
| Bridges / Missing / Broken | 0 / 16 / 2 | 0 / 3 / 2 | 0 / 0 / 1 | **0 / 0 / 1** |
| MRC ellipse / facing (full) | 188 / 52 | **0 / 0** | 12 / 72 | 13 / **40** |
| Min space x / y (nm) | 15.3 / 7.6 | **8.4 / 4.2** | 1.5 / 0.7 | **5.4 / 2.7** |
| VSB shots (0.5 nm tol) | 111 | 124 | 460 | **367** (`-20.2%`) |

### Stage 3 Full 800 mm² Reticle MRC, Multibeam eBeam MDP & MVI v2

- **Reticle OASIS Sizes** (`380.88M` instances, `1.175T` flat boxes / `28.95B` C2 curves): `reticle_800mm2_poly.oas` = `5.5 KB`, `reticle_800mm2_c2_multigon.oas` = `8.8 KB`, `reticle_800mm2_boxes.oas` = `9.3 KB`.
- **Minimal-Promotion Hierarchical MRC (`db_hierbool`, `1.175T` flat boxes)**:
  - `INTERACT` vs keepout/fiducials: `5.40 s`, `2.24 GB` RSS, `33 KB` OASIS.
  - `WIDTH (20 nm)`: `8.04 s`, `3.62 GB` RSS, `18 KB` OASIS (13 cells).
  - `SPACE (20 nm)`: `7.85 s`, `2.53 GB` RSS, `16 KB` OASIS (12 cells).
- **Multibeam Writer & MVI v2**: 4-frame swath (`1,289,560` shots) in `1.96 s` (`277 MB` RSS, `1.1 MB` OASIS, 15 dose layers); `db_mvi` v2 build `0.31 s`, open `0.000 s`, `CHECK OK` across all 15 layers.
- **eBeam Physics & Real-Time Control**: 50 keV `:rel_mott` MC (`1.06 s`, `η_BSE = 0.161`); GB10 CUDA MC (`500k e-` in `1.005 s`, contrast `43.6`); 800 mm² fog center-to-corner delta `70.45%`; Fog+Backscatter PEC `30.15 → 7.41 nm` mask EPE rms (`4.1×` reduction); closed-loop real-time sensor feedback under `+5%` drift reduces dose error `+4.24% → -0.168%` (`25×` reduction); full 800 mm² raw 4-bit raster `4.01 TB` (`119,646` frames), Rosenthal `Tmax = 26.9 K`, `0.27 h` write time (16 columns).
