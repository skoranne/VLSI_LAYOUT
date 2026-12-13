# LiNbO3 Meta-Lens Design and Validation

## 1. Overview
This document describes the lithium niobate (LiNbO3, LN) meta-lens design/analysis flow integrated with the VLSI_LAYOUT/MAGPARSER ecosystem and the Julia compact-FDTD simulation/verification regressions.

LiNbO3 is used for its wide transparency window (~350-4500 nm), strong second-order nonlinearity (d33), electro-optic/piezoelectric tunability, and suitability for nonlinear wavefront shaping (e.g. SHG focusing).

Reference spec: `src/regress/metalens_fdtd/metalens_spec.json` (X-cut LNOI nonlinear focusing metalens, 1550 nm fundamental / 775 nm SHG).

## 2. Design Spec (metalens_spec.json)
- Platform: X-cut thin-film LiNbO3 on insulator (LNOI), crystal c-axis aligned to lab y.
- Aperture: circular, D=40 um, f=50 um, NA=0.3714.
- Unit cell: square pitch p=0.8 um, cylindrical nanopillar, height h=0.75 um.
- Phase map: `phi(x,y) = mod(-(2*pi/lambda0)*(sqrt(x^2+y^2+f^2)-f), 2*pi)`, lambda0=1.55 um.
- 8-level phase codebook: radii 0.135..0.334 um covering 0..2π target phase with simulated phase/transmission/field-enhancement values.
- Materials: Air superstrate; SiO2 substrate (n_omega=1.444, n_2omega=1.4538); LN X-cut (no=2.211/ne=2.138 at 1550 nm, no=2.259/ne=2.179 at 775 nm), point group 3m, chi2 Voigt tensor (d33=25.2, d31=d15=4.4, d22=2.1 pm/V), Pockels tensor.
- Benchmarks: linear focal z=50 um, Airy FWHM 2.145 um, focusing eff >=0.68; SHG focal z=50 um, SHG FWHM 1.073 um; unpatterned slab SHG eta 4.42e-8 at 10 MW/cm2; metalens SHG enhancement 25-100x.

## 3. Simulation Model

### 3.1 Compact 4th-order FD operator
Lele tridiagonal compact first derivative:
`alpha*f'_{i-1} + f'_i + alpha*f'_{i+1} = (a/2h)(f_{i+1}-f_{i-1})`, `alpha=1/4, a=3/2` (4th-order).
Implemented with cyclic periodic solve for convergence proofs and Thomas solve for bounded FDTD domains (`src/regress/metalens_fdtd/test_compact_fd_123d.jl`, `ln_fdtd_compact.jl`).

### 3.2 1D nonlinear LiNbO3 FDTD
Normalized-unit Yee update (E/H staggered) with LiNbO3 nonlinear polarization:
`P_nl = eps0*(chi2*E^2 + chi3*E^3)`, `D = eps_r*E + P_nl`.
Compact 4th-order gradient used for nonlinear-gradient correction term. Sponge absorber boundaries. Probe record gives energy/peak/frequency metrics.
Layout integration: KLayout exports OASIS/GDS layer boxes to nm TSV; script maps boxes to 1D mask/profile and runs FDTD (`export_boxes.py`, `run_metalens_magparser.sh`).

### 3.3 2D/3D validation models
2D TMz scalar FDTD (LiNbO3 disc, nonlinear gradient correction, compact x-derivative) and 3D scalar-wave FDTD proxy (LiNbO3 sphere, leapfrog, compact x-derivative) used for operator/stability validation.

## 4. Phase Space / Dynamical System

### State
1D state: `x(t)=[E_z(x_i,t), H_y(x_{i+1/2},t), P_nl(x_i,t)]`.
Design state: `theta=(R,h,p,duty,gap,xc,eps_r,chi2,chi3,lambda,I0,pol,...)`.

### Dynamics
Maxwell + nonlinear polarization:
`∂t H = -(1/mu0)∂x E`; `∂t D = -(1/eps0)∂x H`; `D=eps0*eps_r(x;theta)*E + P_nl(E)`.
Discrete leapfrog Yee + compact-gradient nonlinear correction; sponge boundaries make system open/dissipative.

### Regimes
- Linear (`chi2=chi3=0`): damped Hamiltonian-like wave flow; driven source gives steady periodic orbit.
- Nonlinear LN (`chi2!=0`): 2ω/SHG + DC components; multi-harmonic attractor; Manley-Rowe invariant manifold `I_ω/ω + I_{2ω}/(2ω)=const`.
- Metalens focusing: spatial phase map steers unit-cell states to focal caustic at z=f; SHG phase doubling with doubled k preserves focal length and halves Airy width.
- Stability: CFL-limited; sponge gives boundary damping. Stable in 1D/2D/3D regressions.

## 5. Design Space Exploration (DSE)
1. Analytic pre-screen: phase equation, NA/Airy, Fresnel, Maker fringe, QPM, Manley-Rowe.
2. Unit-cell sweep (DoE-1): compact FDTD over (R,duty,gap,xc,...) -> (|t|,phi,Gamma,eta_SHG).
3. Codebook quantization: N-level phase/amplitude selection.
4. Full-aperture assembly: apply phase map; validate DoE-2 linear / DoE-3 SHG focal metrics.
5. Convergence/robustness: grid/time refinement and sensitivity.

### Surrogate vs fast simulation
Direct compact-FD is fast enough for 1D/2D unit-cell and validation sweeps (seconds). No surrogate required for current 1D/compact workflow.
Surrogate recommended for full 3D aperture nonlinear DSE: train `(R,h,gap,xc,lambda)->(|t|,phi,Gamma,eta_SHG)` lookup/neural-operator surrogate from compact-FD sweeps; use surrogate for optimization, re-validate selected designs with direct 2D/3D compact-FD.

## 6. Regression Tests (all present)

### Meta-lens / LiNbO3 (`src/regress/metalens_fdtd/`)
| Test | Command | What it checks |
|---|---|---|
| 1D/2D/3D compact FD accuracy + stability | `julia --startup-file=no src/regress/metalens_fdtd/test_compact_fd_123d.jl` | 4th-order convergence (1D/2D/3D), 2D/3D nonlinear FDTD finite/stable |
| Metalens spec/physics verification | `julia --startup-file=no src/regress/metalens_fdtd/test_metalens_design.jl` | spec, dispersion/Fresnel, Maker fringe, QPM, Manley-Rowe, phase/codebook, DoE-1 sweep, Airy/SHG invariance, cloak tensor, FDTD sanity |
| 1D LiNbO3 compact FDTD | `julia --startup-file=no src/regress/metalens_fdtd/ln_fdtd_compact.jl` | nonlinear FDTD run, report, GEANT4 energy-sanity reference |
| Layout-integrated metalens run | `bash src/regress/metalens_fdtd/run_metalens_magparser.sh --design <oas> --layer 66/20 --out /tmp/metalens_fdtd` | KLayout layer export + LiNbO3 compact FDTD |
| Downloaded testcase simulation | `bash src/regress/metalens_fdtd/run_ln_testcases.sh` | downloads COMSOL testcase data, parses refs, runs gap/xc FDTD sweeps |
| Full metalens suite | `bash src/regress/metalens_fdtd/run_metalens_tests.sh` | spec tests + 1D/2D/3D accuracy + 1D FDTD |

### Ebeam mask writer (`src/regress/ebeam_mc/`)
| Test | Command | What it checks |
|---|---|---|
| Ebeam MC regression | `bash src/regress/ebeam_mc/run_ebeam_mc.sh --out /tmp/ebeam_mc_regress --nprimary 20000 --layer BOTH` | LI1/POLY Monte Carlo, photon/phonon stats, GEANT4/G4CMP calibration |
| SKY130 ebeam flow | `bash src/regress/ebeam_mc/run_sky130_ebeam_flow.sh --out /tmp/sky130_flow --nprimary 20000` | mask bias/fracture/shots + MC verify (LI1/POLY) |

### TSV/HBM / 360 / PERSIAN (existing)
| Test | Command | What it checks |
|---|---|---|
| TSV/HBM hierarchical all-angle | `bash src/regress/tsv_hbm/run_tsv_hbm.sh` | hierarchical OASIS, boolean identities, KLayout cross-check, RICTCMP, TRAPMERGE, PNUM, GROW/SHRINK |
| PERSIAN RICT-vs-scanline | `bash src/regress/curvi/run_persian.sh --out /tmp/opencode/persian_full` | 14 Persian designs, 130 checks/design, RICTCMP all pairings x 2 seeds |
| 360° rotation sweep | `python3 src/regress/anyangle/run_359_sweep.py --designs SDT16 --angles 0-359:15 ...` | 0-359° gen/merge/bool/summary |

## 7. Results Summary (pre-ship)
- Compact FD order 4.00 confirmed in 1D/2D/3D.
- 2D/3D nonlinear FDTD stable/finite.
- LiNbO3 mask FDTD + real layout integration PASS.
- Metalens spec/physics suite PASS.
- Downloaded COMSOL testcase simulation PASS.
- Ebeam MC LI1/POLY + GEANT4 calibration PASS.
- SKY130 ebeam flow PASS.
- TSV/HBM hierarchical all-angle PASS.
- PERSIAN full RICT-vs-scanline 0 failures.
- 360° SDT16 sweep 216 records / 212 PASS / 4 CHECK / 0 FAIL.

## 8. Files
- `docs/metalens/METALENS_DESIGN.md` (this document)
- `src/regress/metalens_fdtd/EXPERIMENTAL_CONFIRMATION.md`
- `src/regress/metalens_fdtd/metalens_spec.json`
- `src/regress/metalens_fdtd/{ln_fdtd_compact,simulate_ln_testcases,test_metalens_design,test_compact_fd_123d}.jl`
- `src/regress/metalens_fdtd/{run_metalens_magparser.sh,run_ln_testcases.sh,run_metalens_tests.sh,export_boxes.py}`
- `src/regress/ebeam_mc/{ebeam_mc.jl,ebeam_mc_gpu.jl,calibrate_geant4.jl,sky130_ebeam_flow.jl,run_ebeam_mc.sh,run_sky130_ebeam_flow.sh}`
- `src/regress/tsv_hbm/run_tsv_hbm.sh`
