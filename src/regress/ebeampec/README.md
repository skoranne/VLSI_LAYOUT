# E-beam proximity-effect correction regression (`exec ebeampec`)

```sh
python3 run_ebeampec.py [--exe ../../MAGPARSER.exe] [--tmp out] [--host spark-bc08.local | --host none]
                        [--cuphoton-python ~/venv_cuphoton_host/bin/python] [--bench] [--check-only]
```

`gen_pec_patterns.py` writes the test layout `out/pec.oas`. `ebeampec.ctr.in` runs `exec ebeampec`
on each layer: CPU on this host, plus GPU on the `--host` machine over ssh. `run_ebeampec.py`
checks the `EBEAMPEC` lines and the `.dose` files against closed forms that it computes itself,
independently of the driver. The exit status is 0 when every check passes.

The PSF is the 100 kV Si model: α = 0.03 µm, β = 30 µm, η = 0.7. The threshold is 1/2, the edge
energy of a large pad at dose 1.

| case | pattern | check |
|---|---|---|
| L10 | isolated 0.1 µm line, 400 µm long | uniform-dose edge energy E1 = [erf(w/α) + η erf(w/β)]/(2(1+η)); dose 0.5/E1 (rtol 1e-4) |
| P11 | 600 µm pad (half-plane) | edge energy 1/2 at dose 1; PEC dose 1 (atol 1e-8) |
| G12 | grating, w = 0.1 µm, p = 0.4 µm, 3000 lines | centre-line dose (1+η)/(1+2ηw/p), the classic analytic PEC result (rtol 1e-4); centre < grating edge < isolated line |
| F13 | 200 µm pad with a 0.1 µm line 1 µm away, and the same line 1 mm away | near line < far line; far line against the finite-length closed form (exact mode 1e-9); grid against all-exact erf ≤ 3e-4 at h = 3 µm, and convergent in h; 64 dose classes, edge rms < 1e-3 |
| H14 | L-shaped pad drawn as one polygon, with a line in its notch | MAGPARSER heals the polygon into abutting boxes; no shared edge becomes a control point, and every edge reaches threshold |
| G12N | grating, `correct=0` | no solve; after == before |
| C15 | 60k-shape synthetic 3×3 mm chip | residual < 1e-8; GPU doses equal CPU doses to 1e-8 |
| CAL | synthetic exposure of a random pattern, 2 µm pixels | cuPhoton `xpois.solve_constant_kernel` recovers β within 0.2 % and η within 0.1 %, both locally (CPU) and on the GPU host (CuPy) |

## Results

2026-12-09: `PASS: 0 failure(s)` (`out/regress.txt`). The host is this x86 machine; its K600
cannot run CUDA 13. The GPU host is spark-bc08 (DGX GB10, CUDA 13, CuPy 14.2, cuPhoton 0.2.2 in
`~/venv_cuphoton`).

| check | result |
|---|---|
| L10 edge energy / dose vs erf | 0.294886823 vs 0.294891308; 1.695566 vs 1.695540 (1.5e-5, grid) |
| P11 | E = 0.4999999982, D = 1.0000000036 |
| G12 centre-line dose | 1.259261527 vs (1+η)/(1+2ηw/p) = 1.259259259 (1.8e-6) |
| G12 doses | centre 1.2593 < grating edge 1.4622 < isolated 1.6956 |
| F13 line dose | 1.0235 next to the pad, 1.6956 far away |
| F13 exact far line | 1.695539983600 = 0.5/E1(L=200) |
| F13 grid vs exact | 1.24e-4 at h = 3 µm, 2.40e-5 at h = 1.5 µm (order 2.4) |
| 64 / 256 dose classes | edge rms 6.7e-4 (F13) / 3.6e-3 (chip, CD 4.2 nm) |
| uniform-dose CD error → after PEC | isolated line 37 nm → 0; grating 28 nm → 0; chip 38 nm → 0 (continuous doses) |
| C15 GPU vs CPU | max dose rel diff 4e-10 |
| CAL | β = 30.019, η = 0.70011 (with 1e-3 noise); CPU 65 s (cuPhoton numpy), GB10 6–16 s (cuPhoton cupy) |

Timing, in seconds. Setup is the R-tree, the near matrix and the rasteriser; solve is GMRES; the
remote wall time includes ssh and scp of the shape table. The doses agree with the CPU run to 6e-11.

| shapes | grid | CPU here: setup / solve / total (matvecs) | GB10: setup / solve / total (matvecs) | GB10 wall |
|---|---|---|---|---|
| 60k (MAGPARSER C15) | 1081² | 0.47 / 0.61 / 1.47 (13) | 0.44 / 0.38 / 1.06 (19) | 3.4 |
| 60k (`--bench`) | 1081² | 0.45 / 0.40 / 1.19 (7) | 0.54 / 0.30 / 1.20 (10) | 4.0 |
| 240k | 2081² | 1.87 / 0.79 / 3.21 (7) | 1.32 / 0.40 / 2.02 (10) | 5.3 |
| 960k | 4081² | 8.59 / 4.09 / 14.15 (7) | 3.37 / 1.46 / 5.41 (10) | 13.3 |

Per matvec, the GB10 GPU is about 4x faster at 960k (0.15 s against 0.58 s). Setup (shapely
R-tree and SciPy sparse assembly) always runs on a CPU: on the GB10 that is its own Grace cores,
which are 2.5x faster here than this host. The GPU pays off from about 10^5–10^6 shapes. Below
that, the ssh and scp round trip dominates.

## Notes

- **Dose classes** are logarithmic between the minimum and maximum dose. `classes=N` reports the
  edge rms and CD error after quantisation, as well as the continuous result.
- **Where the PSF error comes from.** Grid mode treats forward scattering exactly and samples
  backscattering on a grid of pitch h = β/10. The dose error is O((h/β)²), a few 1e-5 to 1e-4.
  `exact=1` uses erf for every Gaussian, O(N·neighbours), for small patterns.
- **GPU iterations.** cupyx GMRES checks convergence only at the end of a restart cycle, so the
  GPU path uses restart = 8; SciPy uses 40.
