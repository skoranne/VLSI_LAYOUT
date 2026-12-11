# PIC flow on MAGPARSER: design notes

These notes cover what is built, how the all-angle path works, the JuliaXLS integration
points, and designs for the parts that are not built yet: the circuit simulator, the eigenmode
solver and the schematic/netlist layer.

## 1. All-angle layer engine (built)

- **Region representation**: a region is a canonical trapezoid set (`TrapezoidModule`) with
  integer (dbu) vertices.
- **Booleans** (`TrapBooleanPolygons`): one sweep over both operands after joint snap rounding.
  Every intersection snaps to the 1-dbu lattice once, in both operands together. The results
  are therefore sliver-free: no residue thinner than 1 dbu is created. The OR/AND/NOT/XOR
  identities hold exactly on the 2A area integers.
- **Sizing** (`TrapMorph`): the region is converted to oriented loops (outer CCW, holes CW).
  - Every edge moves along its normal by the rounded offset vector, keeping the exact slope.
  - Corners where the offset edges diverge get the join of the selected corner mode:
    - modes 0–5 are KLayout's `Region.sized` modes, measured black-box (clean-room): cut
      factor f = [0, tan 22.5°, 1, tan 67.5°, 10, 100]. A corner turning by more than
      2·atan f (mode 0: 45°) is cut between q1 + f·d·t_in and q2 − f·d·t_out; otherwise the
      exact miter point is used. Acute corners are therefore limited, never spiked;
    - mode 6 gives round joins with n segments per full circle.
  - Corners where the offset edges converge use the miter point if both edges are long
    enough; otherwise q1 → v → q2. That small reversed loop cancels under the positive
    winding rule.
  - All contours are resolved in one sweep with the positive-winding predicate
    (`TOP_POSITIVE`).
  - Anisotropic GROW (E/N/W/S) keeps the exact Minkowski collar with the box support function.
- **Arcs** stay polygons at the source discretisation (a 720-gon ring stays a 720-gon). Round
  joins add arcs with the requested segment count.
- **Validation against KLayout at 1 nm dbu** (`kl_region_check.py`, `kl_region_ctr_check.py`):
  - merge, cell extraction, literal geometry and SIZE −600 mode 2 are exact (XOR = 0);
  - Booleans and sizing leave XOR residues thinner than 2 dbu (snap-rounding differences only),
    with matching polygon counts;
  - closing and opening are checked step-wise. The chained form is ill-conditioned at
    near-tangent concave junctions: KLayout's own `sized(-d)` of a grow that agrees with
    KLayout's to 1 dbu already differs from KLayout's `sized(d).sized(-d)` by a 64-dbu sliver.
- **Checks** (`pic_check`): width, space and separation as Euclidean edge-pair checks on
  oriented loops, with KLayout conventions. A grid hash finds candidate pairs; each edge is
  clipped to the facing half-plane before the segment–segment distance. Violation counts match
  KLayout on the photonic test layout (14/14, 3/3, 24/24; 858 vs 850 for a check at a limit
  where the 720-gon is narrower than the limit everywhere, because of edge fragmentation).

## 2. JuliaXLS integration points (built)

- `src/db/pic_api.h` is a plain C ABI that Julia can `ccall`. It uses int64 dbu arrays and
  0-based CSR ring offsets (`nr, off[nr+1], x[], y[]`), with outer rings CCW and holes CW.
- `libmagpic.so`: build it with `make -f Makefile.nvf libmagpic.so` in `src/`. It is built with
  `-fpic` into `src/picso/` and contains `liblayoutdb.a`.
  - Regions: `mpr_from_rings`, `mpr_bool` (OR/AND/NOT/XOR), `mpr_size` (mode, nseg),
    `mpr_grow4`, `mpr_count`/`mpr_get` (oriented loops grouped per polygon), `mpr_area2`,
    `mpr_digest`, `mpr_write` (exact trapezoids to an OASIS writer), `mpr_free`.
  - OASIS writer: `ldb_ow_open`/`begin_cell`/`rect`/`polygon`/`placement`/`end_cell`/`close`.
  - Checks and cross-sections: `pic_check`, `pic_xsect`.
  - Router: `pic_router_*`.
- `src/regress/pic/magpic.py` is the reference ctypes wrapper. The Julia package
  `julia/MagPhotonics` (a separate agent) loads `$MAGPIC_LIB` → `src/libmagpic.so` →
  `src/db/liblayoutdb.so` and wraps the same functions.
- Thread safety: region handles are independent. `mpr_size` sets the corner mode under an
  OpenMP critical section and restores it afterwards.

## 3. Cross-section extraction for a mode solver (built) → eigenmode solver (design)

Cross-section extraction, built: `pic_xsect(rings, p0, p1)` (CTR `exec xsect`) returns the
intervals of the cut line inside each layer. For a cut perpendicular to a waveguide, the
layer stack (core, slab/rib, heater, metal) plus per-layer z ranges from the technology gives
the 2D cross-section as rectangles in (s, z). Example: the ring cell cut at x = 0 gives the bus
[1.05, 1.55] µm, the gap, then the ring [1.75, 2.25] µm (KLayout-verified).

Poynting-like eigenmode solver, design only:

- **Input**: YAML holding the wavelength, the material indices (or Sellmeier coefficients), the
  stack (layer → z0, z1, material), the cut intervals (from `pic_xsect`), the simulation window
  and PML, the mesh controls (min/max cell, growth ratio, nodes per wavelength in the material)
  and the number of modes.
- **Mesh**: a non-uniform tensor-product Yee grid. Every material interface (interval end, z
  boundary) is a grid line. Cells grow geometrically away from interfaces, with bounds on
  the growth ratio. Interface cells use averaged permittivity (anisotropic subpixel
  smoothing, Farjadpour et al.) for second-order convergence.
- **Operator**: the full-vector finite-difference eigenproblem for (Hx, Hy) on that grid
  (Fallahkhair–Li–Murphy formulation). This is a sparse complex matrix with PML stretching.
  Solve it with shift-invert Arnoldi around β = k0·n_core (ARPACK, or KrylovKit.jl when hosted
  in JuliaXLS). Outputs are n_eff, n_g (by finite difference in λ), the field profiles,
  confinement factors and the TE/TM fraction.
- **Validation**: the 500 × 220 nm Si strip in SiO2 at 1550 nm, TE0. Published values
  (Lumerical/MPB/FIMMWAVE) give n_eff ≈ 2.44 and n_g ≈ 4.2. Required: convergence below 1e-4
  in n_eff under mesh refinement, a mesh-independent result between uniform and non-uniform
  grids, and agreement with MPB on the same geometry.
- **Integration**: `exec xsect` writes CSV. A Julia driver reads it together with the stack
  YAML, so the solver can sit in JuliaXLS and call `pic_xsect` in-process.

## 4. Rubyx-like circuit (S-matrix / SPICE) simulator (design only)

- **Netlist**: instances of compact models with optical ports (2 polarisation × 2 direction
  modes) and electrical terminals.
- **Frequency domain**: per wavelength point, assemble the block S-matrices and connect ports
  with the Redheffer star product, or solve the global sparse system
  (I − S·C)·a = S·b_in. Waveguide models come from the mode solver (n_eff(λ), n_g, loss) and
  the routed lengths (`pic_router_centerline` gives exact centre-line lengths, including bends).
- **Time domain**: digital-filter (vector-fitted, pole-residue) models of each S-parameter
  block, stepped together with an electrical MNA solver for the drivers and heaters. This is
  the SPICE side: the electrical netlist exported in SPICE syntax, co-simulated through a
  shared timestep.
- **Library**: waveguide, directional coupler (coupled-mode with the gap taken from
  `pic_check` separation), ring (built from coupler + waveguide), MMI, taper, grating coupler
  (from a table), thermo-optic phase shifter (heater region overlap from REGION
  `ht * clad`).

## 5. Schematic / netlisting (deferred)

Device symbols, multi-terminal nets, inspect net, group/ungroup terms, batch rename with
preview, probes and SPICE export were not implemented in this round. The connectivity pieces
already exist:

- `CONNECT`/`NET_ID` (FASCL) derives nets from geometry;
- DEF2OASIS net properties carry names;
- `db_netxcheck` cross-checks the two.

A schematic layer would need a new netlist model (instances, terms, nets, buses) with a
rename journal for preview/undo, plus a SPICE writer. It was deferred because the
layer-operation and router priorities used the available time, and a credible schematic
editor is a UI-heavy MAGVIEWER feature. The natural place is a `src/db/pic_netlist.{hpp,cpp}`
model behind the same C ABI, with ports taken from the router's `pic_port`s.
