# Ebeam mask writer Monte Carlo (Julia)

`ebeam_mc.jl` is a Julia Monte Carlo engine for ebeam mask-writing analysis on dense layout layers (SKY130 LI1/POLY). It models primary electron scattering/energy loss, phonon deposition, photon generation, deposited dose, and mask-writer quality checks (contrast, proximity leakage, missing dose).

## Run

CPU (quick, regression-safe):

```bash
julia --startup-file=no src/regress/ebeam_mc/ebeam_mc.jl --synthetic-sky130 --layer LI1 --out /tmp/ebeam_li1 --nprimary 5000 --pixel-nm 40
julia --startup-file=no src/regress/ebeam_mc/ebeam_mc.jl --synthetic-sky130 --layer POLY --out /tmp/ebeam_poly --nprimary 5000 --pixel-nm 40
```

Real layer boxes (TSV: `xlo ylo xhi yhi` in nm):

```bash
julia --startup-file=no src/regress/ebeam_mc/ebeam_mc.jl --input layer_boxes.tsv --layer LI1 --out outdir --nprimary 200000
```

GPU (long-running; requires CUDA.jl functional):

```bash
julia --project=... src/regress/ebeam_mc/ebeam_mc.jl --synthetic-sky130 --layer LI1 --gpu --nprimary 2000000
```

## Outputs

`report.txt` (pass/fail + dose/phonon/photon metrics), `dose.tsv`, `phonon.tsv`, `photon.tsv`.

## Pass criteria (self-check)

- contrast = mean_written_dose / mean_unwritten_dose >= 3.0
- proximity_fp (unwritten pixels above 15% of mean written dose) <= 0.10
- missing (written pixels below 40% of mean written dose) <= 0.10

(The code's thresholds are `missing` below 5 % of the mean, limit 0.35; the line above is older text.)

## Circular shot lists (`--shots`): verifying CircleRule / CircleOpt

`--shots` runs the MC on a circular e-beam shot list instead of a pixel layer, to check the printed
image of `src/regress/ebeam_circle` (CircleRule / CircleOpt, Zhang et al. DAC'24,
doi:10.1145/3649329.3655926) independently of the analytic PSF model. See `docs/ebeam/README.md`
for the method and results.

```bash
julia --startup-file=no src/regress/ebeam_mc/ebeam_mc.jl --shots DIR/disc/shots_circleopt.csv \
  --target DIR/disc/target.tsv --out /tmp/mc_disc [--combine max|sum] [--beam-blur-nm 10] \
  [--e-per-px 400] [--eta 0.5] [--sigma-long-um 10] [--dose-delta 0.05] [--blur-delta 0.10] \
  [--epe-nm 5] [--energy-keV 50] [--thickness-nm 100] [--seed 130]
```

- Shots CSV: `id,x_nm,y_nm,r_nm,dose_rel` (written by `circle_fracture.jl` and by
  `db_multibeam_writer fracture=circle`). Target TSV: `CircleFrac.write_target_tsv`, or
  `db_multibeam_writer ... fracture=circle target_tsv=file`.
- Source: each shot is a disc written with a Gaussian beam blur `--beam-blur-nm`. Electrons enter
  uniformly over the disc (weight `dose_rel`) and are transported with the same `scatter_step!` as
  the pixel mode. `--combine max` exposes the union once: a proposal is accepted with probability
  1/(number of shots covering it), as a raster writer rendering the circles would. `--combine sum`
  lets overlapping shots add dose, as a per-shot circular beam would.
- PSF calibration (`mc_point_psf`): the energy-weighted lateral spread of the transport, giving
  σ_mc = 2.67 nm with 5.5 % of the energy beyond 3σ at 50 keV in 100 nm of resist. The analytic
  model and the optimiser then use σ_f = √(σ_beam² + σ_mc²) = 10.35 nm, so model and MC share one
  forward PSF.
- Process corners: the nominal case and the two blur corners (σ_f × (1 ∓ δ)) are separate MC runs
  with the beam blur adjusted, and the dose corners scale the nominal run. The film has no
  substrate, so the long-range term η·G_b⊗D of the writer PSF is added analytically (a hybrid
  model, also used by the optimiser).
- Report `report_shots.txt` fields:
  - MC and analytic L2, PVB, EPE violations, mean and max |EPE|;
  - contrast, proximity_fp, missing (`quality_pass`) and phonon/photon shares and event counts;
  - `mc_analytic_agree`, which is also `pass`. It requires:
    - |Δ mean EPE| ≤ 1 nm;
    - |Δ EPE violations| ≤ max(3, 10 %);
    - |ΔL2| ≤ max(30 %, 32 px², 0.25 px² per target boundary pixel × √(400/e_per_px)).

  The last L2 term is MC shot noise. Noise moves the threshold crossings by a fraction of a
  pixel, so an optimised shot list, whose edges sit exactly on the target, reads a higher MC L2.
  For li1 CircleOpt the MC L2 is 2080 at 400 e/px and 1024 at 1600 e/px, against an analytic 896.
  The legacy quality heuristic is reported but not gated, because the hole of a ring fails its
  proximity test by construction.
