# MagFDTD validation and speed (GB10, 2026-12-11)

Host: NVIDIA GB10 (sm_121, unified memory), Julia 1.13.4, CUDA.jl 6 (CUDACore 6.6),
KernelAbstractions 0.10. MEEP 1.36.0 (conda-forge `pymeep` nompi, OpenMP, 8 threads)
in `/scratch1/skoranne/PNR_EXPERIMENT/pic_curvilinear/envs/meep`. Both codes run the same
`SimSpec`, which carries the geometry from the MagPhotonics PCells, the sources, monitors,
frequencies, resolution and Courant number 0.5. MEEP has subpixel averaging on.
Native FDTD uses Float32 fields, FP64 DFT accumulators, and Kottke smoothing (×8
supersampling).

Logs are in `bench/runs/`. Re-run with `tools/memguard.sh 25 -- julia --project=. bench/<script>.jl`
(`WHICH=gpu,meep`). MEEP results are cached per byte-identical script.

## 1. Straight waveguide

### 2D, effective index (n_core = 2.8495, n_clad = 1.444, w = 0.5 µm, in-plane TE / Hz)

`validate_straight2d.jl`, res 25. Transmission is |a₊(out)/a₊(in)|² over 1.45–1.66 µm.

| | T (min..max) | back-reflection | n_eff (mode solver) | n_eff propagated by the FDTD | run time | Mcell/s |
|---|---|---|---|---|---|---|
| native GPU | 0.99999 – 1.00000 | 1.6e-4 | 2.49432 | 2.51513 | 0.43 s | 1400 |
| native CPU (8 thr) | 1.00000 – 1.00001 | 1.6e-4 | 2.49432 | — | 1.67 s | 363 |
| MEEP (8 thr) | 0.99978 – 1.00008 | 1.1e-4 | 2.49047 (MPB) | 2.51917 | 1.35 s | 443 |

* Exact slab value for this 2D model is **2.493171**. My mode solver gives 2.49432 at res 25
  (+0.046%) and 2.49312 at res 50 (−0.002%). MEEP's MPB gives 2.49047 at res 25 and 2.48616
  at res 50 (−0.28%). Separately, `get_eigenmode` at res 50: Hz 2.48616, Ez 2.62708, against
  exact 2.49317 / 2.63093.
* The *propagated* index (the phase advance between monitors) includes Yee numerical
  dispersion at about 15 cells per material wavelength. The two FDTDs agree to **0.16%**.

### 3D, SOI strip 500 × 220 nm, SiO2 BOX and cladding (full stack via `stacked_3d`)

`validate_straight3d.jl`, res 30, 2.7 M cells, 10 200 steps, quasi-TE source.

| | T(1550) | T (min..max) | propagated n_eff | run time | Mcell/s |
|---|---|---|---|---|---|
| native GPU | 1.0046 | 1.0014 – 1.0058 | **2.45775** | **20.3 s** | 1366 |
| MEEP (8 thr) | 1.0003 | 0.9999 – 1.0007 | **2.46390** | 419.5 s | 64.5 |

* Propagated n_eff agrees to **0.25%**. Speed-up is **20.7×**.
* The native source and overlap use a *semi-vectorial* quasi-TE mode (Ey major). Its n_eff
  over-estimates: 2.457 → 2.486 → 2.478 → 2.489 at res 30/60/90/120, against MPB 2.372 →
  2.415 → 2.431 at res 30/60/90 and the full-vector literature value of about 2.44. That is why
  T reads about 0.5% above 1: the launch and projection mode is not the exact discrete mode.
  A full-vector FD mode solver is listed as deferred.

## 2. Ring resonator (all-pass, R = 5 µm, w = 0.5 µm, gap 0.15 µm, 2.5D effective index)

`validate_ring2d.jl`, 16 × 14 µm, res 40 (384 k cells), 301 frequencies over 1.50–1.61 µm,
both runs stopped at t = 2500 (200 000 steps). Resonances and Q come from harmonic inversion
of Hz probed in the ring: native matrix-pencil `harminv` vs MEEP `Harminv`. FSR is the mean
resonance spacing. The analytic FSR is 1/(n_g·2πR), with n_g = 3.1419 from the mode solver
for the straight waveguide, i.e. 0.010131 µm⁻¹ = 24.34 nm.

| | resonances λ (nm) [Q] | FSR (µm⁻¹) | FSR error vs analytic | run time |
|---|---|---|---|---|
| native GPU, res 40 | 1591.20 [8037], 1566.24 [9361], 1541.95 [10774], 1518.42 [12613] | 0.010041 | −0.89% | **25.6 s** (DFT every 5 steps; 73 s with DFT every step) |
| MEEP, res 40 | 1594.25 [7429], 1569.18 [8686], 1544.77 [9927], 1521.05 [11811] | 0.010062 | −0.68% | 235.3 s |
| native GPU, res 60 | 1589.92 [8149], 1564.88 [9250], 1540.55 [10958], 1516.93 [12833] | 0.010087 | −0.43% | 216 s |
| native GPU, res 80 | 1589.49 [8179], 1564.42 [9564], 1540.08 [10992], 1516.45 [12752] | 0.010101 | −0.29% | 471 s |
| MEEP, res 60 | 1591.89 [7732], 1566.74 [8923], 1542.38 [10251], 1518.71 [11747] | 0.010089 | −0.41% | 743.8 s |

* GPU vs MEEP at equal resolution: FSR ratio **0.9979** at res 40 and **0.9998** at res 60.
  Q agrees within 8%. Resonance λ differs
  by −2.86 nm on average (0.18% in n_eff). After shifting the MEEP spectrum by that offset, the
  through-port spectra agree to RMS 0.027 (inner half band).
* Native convergence is second order. Successive differences of the first resonance are 1.29
  and 0.43 nm (ratio 2.9, against 2.86 expected for h²). Richardson extrapolation gives 1588.9 nm.
  MEEP converges the same way: 1594.25 → 1591.89 nm, extrapolating to 1590.0 nm. The two codes'
  resonance difference shrinks from 3.05 nm (res 40) to 1.97 nm (res 60). The extrapolated
  limits are 0.07% apart, which is within what different subpixel-smoothing schemes for the
  curved boundary leave. The FSR error vs the straight-guide analytic value shrinks
  (−0.89 → −0.43 → −0.29%) toward the residual bend dispersion.
* Speed at equal accuracy settings: **9.2×** (GPU 25.6 s vs MEEP 235 s).

## 3. Grating coupler (uniform, x–z cross-section of the `grating_coupler` PCell)

`validate_grating2d.jl`: SOI 220 nm, 70 nm etch, 2 µm BOX on a Si substrate, oxide cladding.
Period 0.6341 µm (from `grating_period(1.55, 10°, 0.5)`), ff 0.5, 25 teeth. TE (E out of
plane), res 50, 41 frequencies over 1.45–1.66 µm. Efficiency = power coupled into a Gaussian
beam (MFD 10.4 µm, 10° in SiO2, centre x0 = 4.63 µm from the grating start, the native optimum)
÷ incident mode power. The same Julia post-processing is applied to both codes' DFT fields.

| | peak η | peak λ (interpolated) | 1 dB BW | fraction diffracted up | run time | Mcell/s |
|---|---|---|---|---|---|---|
| native GPU | **0.5535 (−2.57 dB)** | 1551.80 nm | 38 nm | 0.664 | **5.5 s** | 2025 |
| MEEP (8 thr) | **0.5588 (−2.53 dB)** | 1552.56 nm | 38 nm | 0.669 | 31.1 s | 345 |

* η ratio 0.990, max |Δη(λ)| = 0.010, peak shift 0.75 nm. Speed-up **5.6×**.
* The peak lands at the 1550 nm design wavelength, so the PCell's Bragg period is correct.

## 4. Raw throughput (`speed.jl`, Float32, CPML on all sides, no monitors)

| grid | GPU (GB10) | CPU (8 threads) |
|---|---|---|
| 2D 2000 × 2000 | 2499 Mcell/s | 634 Mcell/s |
| 3D 200³ | 1830 Mcell/s | 987 Mcell/s |
| 3D 400 × 300 × 150 | 2249 Mcell/s | 1038 Mcell/s |

MEEP on the same host (8 OpenMP threads) reached 305–475 Mcell/s in 2D and 64.5 Mcell/s in 3D,
including its DFT monitors. The native CPU backend (KernelAbstractions on 8 Grace threads)
is already about 15× faster than MEEP in 3D. The GPU adds a further 2.2× on 3D and 3.9× on 2D.
GPU/CPU throughput is memory-bandwidth bound: about 180 B per cell-step, with the CPML auxiliary
updates skipped outside the PML.

## Summary of speed vs MEEP (same spec, MEEP 8 OpenMP threads)

| case | native GPU | MEEP | speed-up |
|---|---|---|---|
| 2D straight (60 k cells) | 0.43 s | 1.35 s | 3.1× |
| 2D ring, res 40 (384 k cells, 200 k steps, 301 freqs × 2 monitors) | 25.6 s | 235 s | 9.2× |
| 2D grating x–z, res 50 (~0.5 M cells) | 5.5 s | 31.1 s | 5.6× |
| 3D straight, res 30 (2.7 M cells) | 20.3 s | 419 s | 20.7× |
