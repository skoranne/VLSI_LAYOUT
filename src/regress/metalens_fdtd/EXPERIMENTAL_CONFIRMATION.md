# Experimental Confirmation: LiNbO3 Meta-Lens Compact-FD FDTD

## Scope
This note records pre-ship accuracy/regression evidence for the LiNbO3 meta-lens simulation path and describes the phase-space / dynamical-system view used for design-space exploration (DSE).

Artifacts:
- `ln_fdtd_compact.jl` — 1D nonlinear LiNbO3 FDTD (4th-order compact Lele derivative for nonlinear-gradient correction), KLayout/MAGPARSER mask export integration.
- `test_compact_fd_123d.jl` — 1D/2D/3D compact-derivative convergence + 2D/3D FDTD stability regressions.
- `test_metalens_design.jl` — spec/tensor/Maker-fringe/QPM/Manley-Rowe/phase-codebook/DoE/cloak checks.
- `simulate_ln_testcases.jl` — downloaded COMSOL testcase data + compact-FDTD parameter sweeps.
- `metalens_spec.json` — X-cut LNOI nonlinear focusing metalens spec.

## 1. Fourth-Order Compact FD Accuracy (1D/2D/3D)

Operator (Lele tridiagonal, periodic form used for convergence proof):
`alpha f'_{i-1} + f'_i + alpha f'_{i+1} = (a/2h)(f_{i+1}-f_{i-1})`, `alpha=1/4, a=3/2` (formal 4th order).

Measured max-norm error on smooth periodic analytic field (`sin/cos` products), periodic cyclic solve:

| Dim | grid | h | max error | observed order |
|---|---:|---:|---:|---:|
| 1D | 64  | 2π/64  | 5.167e-07 | - |
| 1D | 128 | 2π/128 | 3.227e-08 | 4.00 |
| 1D | 256 | 2π/256 | 2.016e-09 | 4.00 |
| 2D | 32x32   | 2π/32  | 8.295e-06 | - |
| 2D | 64x64   | 2π/64  | 5.167e-07 | 4.00 |
| 2D | 128x128 | 2π/128 | 3.227e-08 | 4.00 |
| 3D | 16x16x16 | 2π/16 | 1.346e-04 | - |
| 3D | 32x32x32 | 2π/32 | 8.295e-06 | 4.02 |
| 3D | 64x64x64 | 2π/64 | 5.167e-07 | 4.00 |

Result: observed order ~4.00 in 1D/2D/3D (PASS).

## 2. 2D/3D FDTD Stability (LiNbO3-like nonlinear medium)

2D (TMz scalar, 100x100, nt=500, LiNbO3 disc eps_r=20.25, chi2 gradient correction): finite, maxE=6.968e-4, energy=3.235e-5 (PASS).
3D (scalar wave proxy, 40x40x40, nt=200, LiNbO3 sphere eps_r=20.25, nonlinear correction): finite, maxE=2.61, energy=18.31 (PASS).

These confirm the compact operator + nonlinear correction remain numerically stable under CFL-limited time steps (2D dt=0.35dx, 3D dt=0.2dx).

## 3. 1D LiNbO3 Meta-Lens / Mask Regression

Real-layout integration (KLayout export of OASIS layer 66/20, 495906 boxes -> 1D mask profile, 4th-order compact FDTD): PASS.
`peak=5.0438202609777 energy=2143.1578682312247 f_est_hz=0.0001` (normalized units), report includes GEANT4 photon-transport energy-sanity reference (physically non-equivalent; marked false).

Downloaded testcase simulation (`metaleixu/...` COMSOL exports): reference resonances extracted (gap_T11 1158.221 nm, gap_T22 1209.293 nm, xc_T11 1127.905 nm, xc_T22 1188.281 nm); compact-FDTD gap/xc sweeps executed and reported (PASS).

## 4. Spec/Physics Verification

`test_metalens_design.jl` PASS (all checks): spec sanity; LiNbO3 dispersion (`no=2.211, ne=2.138`); Fresnel (`R_o=0.14224, R_e=0.13152`); birefringent retardation; Maker fringe (`dk=3.324e5 1/m`, `Lc=9.451 um`, null at 2Lc, peak at Lc); QPM quadratic gain; Manley-Rowe invariant (rel err 0); metalens phase equation/codebook/quantization (max qerr 0.781 rad, 8 levels); DoE-1 FDTD radius sweep (radius-sensitive energy/SHG); DoE-2/3 Airy focal (`FWHM=2.145 um`, `FWHM_2w=1.073 um`, invariance ratio 0.5, SHG enhancement range 25-100x over slab); cloak tensor reference; nonlinear FDTD sanity.

## 5. Phase Space and Dynamical-System View (LiNbO3 Meta-Lens)

### State vector
For the 1D normalized Maxwell-nonlinear polarization system:
`x(t) = [E_z(x_i,t), H_y(x_{i+1/2},t), P_nl(x_i,t)]`, `i=1..N`.

Extended design-state (slow/design variables): `theta = (R, h, p, duty, gap, xc, eps_r, chi2, chi3, lambda, I0, pol, ...)` where R pillar radius, h height, p pitch, duty/fill, gap/xc meta-atom asymmetry, material susceptibilities, wavelength/intensity/polarization.

### Continuous dynamics
`∂_t H = -(1/mu0) ∂_x E`
`∂_t D = -(1/eps0) ∂_x H`, `D = eps0*eps_r(x;theta)*E + P_nl(E)`
`P_nl(E) = eps0*(chi2*E^2 + chi3*E^3)` (instantaneous nonlinear polarization model used in compact FDTD; full dispersive model would add ODEs for P).

Discretized (leapfrog Yee + compact gradient correction):
`H^{n+1/2}=H^{n-1/2} - (dt/mu0) D_x^{(4c)} E^n`
`E^{n+1}=E^n + (dt/eps_eff)(D_x H^{n+1/2} - (P_nl^{n+1}-P_nl^n)/dt - g(E^n, D_x^{(4c)}E^n))`
with sponge boundary (dissipative map) making the finite computational domain an open dynamical system.

### Phase-space structure
- **Linear regime (chi2=chi3=0, fixed epsr)**: linear Hamiltonian-like wave flow in (E,H) with damping at sponge boundaries; fixed point is the zero field (attractor of the open damped system). Driven periodic source creates a limit cycle / steady-state periodic orbit at source frequency.
- **Nonlinear LiNbO3 regime (chi2!=0)**: quadratic polarization injects 2ω (SHG) and DC rectification terms; trajectories leave the single-frequency orbit and occupy a toroidal/ multi-harmonic attractor in spectral phase space (ω,2ω,...). Energy transfers between harmonics along Manley-Rowe invariant manifold: `I_ω/ω + I_{2ω}/(2ω)=const` (verified).
- **Birefringent/anisotropic extension (2D/3D tensor)**: state expands to (Ex,Ey,Ez,Hx,Hy,Hz,P) with crystal-frame tensor map; ordinary/extraordinary modes form coupled invariant subspaces; x-cut geometry couples through d33/d31/d22.
- **Metalens focusing as phase-space steering**: the lens phase profile `phi(r)=-(2π/λ)(sqrt(r^2+f^2)-f)` is a spatially varying initial phase map over unit-cell states. Each meta-atom is a local dynamical element whose transmitted amplitude/phase is a point on the unit-cell response manifold; the array imposes a coherent phase gradient that drives the far-field trajectory to a focal fixed point (caustic) at z=f.
- **SHG focusing invariance**: because P^(2)~E^2 doubles phase while k doubles at 2ω, the SHG phase-space trajectory focuses at the same z=f but with half-width (Airy scaling) — a symmetry of the nonlinear map.
- **Stability**: CFL bounds the discrete timestep; sponge provides absorbing boundary (negative Lyapunov contribution at boundary). Observed stable in 1D/2D/3D tests. Nonlinear term can destabilize at large amplitude; normalized model and clamped 3D proxy remain bounded.

## 6. Design-Space Exploration (DSE)

### Design axes
1. Geometry: radius R, height h, pitch p, duty/fill, gap, xc shift (meta-atom library).
2. Material/crystal: x/z-cut, eps tensor (no,ne), chi2 tensor (d33,d31,d22), poling/QPM period.
3. Optical: wavelength, polarization, incidence angle, pump irradiance.
4. System: aperture D, focal length f, NA, target phase quantization levels.
5. Metrics: transmission |t|, phase phi, local field enhancement Gamma, SHG efficiency eta_SHG, focal FWHM, focusing efficiency, bandwidth/thermal sensitivity.

### DSE flow (implemented/validated)
1. **Analytic pre-screen**: phase equation + NA/Airy/Fresnel/Maker-fringe/QPM/Manley-Rowe formulas (fast, exact) — eliminates infeasible regions.
2. **Unit-cell library sweep (DoE-1)**: compact FDTD over (R,duty,gap,xc) to map (|t|,phi,Gamma,eta_SHG). This is the expensive inner loop.
3. **Codebook quantization**: select N-level phase codebook (8-level demonstrated) minimizing phase RMS while keeping |t| high.
4. **Full-aperture assembly**: place codebook cells by phase map; validate focal spot/efficiency (DoE-2 linear, DoE-3 SHG).
5. **Convergence/robustness**: grid/time convergence (demonstrated 4th-order), sensitivity to gap/xc/thermal.

## 7. Surrogate Model vs Fast Simulation

### Do we need a surrogate model?
**Short answer: not required for the current 1D/compact unit-cell workflow; recommended for 2D/3D full-aperture and large DSE sweeps.**

### Evidence (measured here)
- 1D compact FDTD (nx=800, nt=4000): ~sub-second to seconds in Julia (PASS runs completed interactively).
- 2D compact FDTD (100x100, nt=500): seconds.
- 3D compact scalar FDTD (40x40x40, nt=200): seconds (small proxy).
- 1D/2D/3D compact-derivative convergence tests: complete in seconds.
- Real-layout 1D mask-FDTD (495k exported boxes mapped to 800-point profile): completed in one run.
- Meta-atom DoE-1 sweep (5 radii x 2500 steps): seconds.

### Decision
| Regime | Cost | Recommendation |
|---|---:|---|
| 1D mask/profile FDTD, analytic checks, small sweeps | seconds | **Direct simulation is fast enough.** No surrogate needed. |
| 2D unit-cell/meta-atom library (100s-1000s cells) | minutes-hours total | Direct simulation feasible; surrogate optional for interactive tuning. |
| 3D full-aperture metalens (40um, 25nm grid => very large) | hours-days (full-wave) | **Surrogate/model reduction needed** (unit-cell lookup table + phase/amplitude surrogate, neural operator, or diffraction-propagation hybrid). |
| Nonlinear SHG full-aperture 3D + thermal/electro-optic coupling | very high | **Surrogate required** for DSE; use physics-informed surrogate trained on compact-FD/FDTD unit-cell data. |

### Recommended hybrid DSE (best of both)
- Use **fast compact-FD direct simulation** for unit cells and 1D/2D validation (ground truth, cheap).
- Build a **surrogate/lookup table** ` (R,h,gap,xc,lambda) -> (|t|,phi,Gamma,eta_SHG)` from compact-FD sweeps.
- Use surrogate for full-aperture phase-map optimization / inverse design; re-validate selected designs with direct 2D/3D compact-FD FDTD.
- Keep analytic invariants (Maker fringe, Manley-Rowe, Airy/focal invariance) as hard constraints.

## 8. Ship Readiness

Passed before ship:
- 1D/2D/3D 4th-order compact FD convergence (order 4.00). PASS.
- 2D/3D FDTD stability (finite). PASS.
- 1D LiNbO3 mask FDTD + real layout integration. PASS.
- Spec/physics verification suite. PASS.
- Downloaded testcase simulation. PASS.

Known limits (documented, not blockers for this scope):
- Current production solver path is 1D normalized FDTD proxy; 2D/3D are compact-operator/stability-validated but not full tensor 3D Maxwell product solvers.
- GEANT4 comparison is energy-sanity only (particle transport != optical FDTD).
- Full-aperture 3D nonlinear metalens optimization requires surrogate/hybrid DSE (see §7).
