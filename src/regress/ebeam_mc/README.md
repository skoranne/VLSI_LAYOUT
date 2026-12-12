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
