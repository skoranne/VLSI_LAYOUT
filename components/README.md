# Components

Small Fortran 2018 modules for geometry, sparse linear algebra, FEM, electrostatics and FDTD. They
do not depend on MAGPARSER's `Layer`, on CTR files or on global state.

    make FC=gfortran check        # also FC=ifx; DEBUG=1 adds bounds/FPE checks; OMP=0 is serial

| Module | Provides | Uses |
|---|---|---|
| `fc_kinds` | kinds, status codes, `PI` | |
| `fc_sort` | stable `argsort` for int64 and real64 | kinds |
| `fc_operator` | abstract `linear_operator%apply(x, y)` | kinds |
| `fc_sparse` | CSR from triplets, product, symmetric Dirichlet elimination | operator |
| `fc_krylov` | Jacobi-preconditioned CG, reports non-SPD operators | operator |
| `fc_quadrature` | Gauss-Legendre, square and triangle rules of any order | kinds |
| `fc_mesh` | triangle / quadrilateral mesh, rectangle generator | kinds |
| `fc_fem` | diffusion and plane elasticity assembly, load vector | mesh, quadrature, sparse |
| `fc_electrostatics` | capacitance matrix of a layered 2D cross-section (matrix-free) | operator, krylov |
| `fc_fdtd2d` | 2D Yee scheme with convolutional PML | kinds |
| `fc_polygon` | exact area, point location, simplicity on integer coordinates | `../src/exact_predicates.f90` |

## Rules

1. `private` by default; `intent` on every argument; no module variables.
2. Library code does not print or stop. It returns `FC_OK`, `FC_BAD_ARGUMENT`, `FC_NOT_CONVERGED` or
   `FC_BREAKDOWN`.
3. `class(...)` appears only at the operator level (one dispatch per product). Hot loops are
   procedures on plain explicit-shape arrays, because ifx writes type descriptors in the prologue of
   polymorphic procedures and that destroys thread scaling.
4. A discretisation and a solver meet only in `linear_operator`. CG does not know about CSR, and the
   capacitance solver never forms a matrix.
5. Each module is tested against a closed form or an exact discrete solution, not a stored output.
6. Do not use `.and.` / `.or.` as a guard for an array reference or an optional argument: Fortran may
   evaluate both sides.

## What the tests establish

| Test | Reference | Criterion |
|---|---|---|
| Poisson, both elements | `sin(pi x) sin(pi y)` | error ratio 4 +- 0.2 per halving of h |
| Elasticity patch test, distorted mesh | linear displacement | 1e-14 absolute |
| Two dielectric layers | series capacitors | 1e-9 absolute |
| Coaxial line | `2 pi eps / ln(b/a)` | 0.3 % |
| Wires over a plane | symmetry, charge neutrality | 1e-8 |
| FDTD cavity mode, 5000 steps | discrete dispersion relation | 1e-10 |
| FDTD PML | same pulse in a domain too large to reflect | 1e-4 of the peak |
| Polygon predicates | hand-computed cases, one unit off a 2.8e9 diagonal | exact |

## Compiler notes

ifx 2025.0 aborts (error 5623) on `do concurrent` over a two-index space with `-g -qopenmp` in
`fc_fdtd2d` and `fc_electrostatics`; these kernels therefore use `omp parallel do` + `omp simd`.
nvfortran is supported by the makefile but has not been tried. No component offloads to a GPU yet.

## Where further components should come from

| Next | Source | Remark |
|---|---|---|
| Sparse direct solver interface | ModernNastran `src/kernels/nastran_solver_api.f90` | abstract factorisation types and status codes; fits rule 4 |
| Eigenvalues | ModernNastran `eighx/fortran/eighx.f90` | closest to library-ready |
| Shell and solid elements | ModernNastran `q4shps.f90`, `nastran_emg_device.f90` | use NASTRAN results as the reference |
| Segmented scan / reduce | nesl `rt-fortran/vx_kernels.tmpl.f90` | `do concurrent` |
| 3D FDTD | MagFDTD `fdtd.jl` | port; the Julia tests are the reference |
| Boundary elements | CurvilinearTSV | port |
| GMRES | none found | needed for non-symmetric operators |
| Trapezoid sweep, snap rounding | `src/trap_merge.f90`, `src/rict.f90` | already independent of `Layer`; move when the API settles |

The surveyed repositories contain about 10 sorts, 5 union-finds, 3 CG solvers and 2 CPMLs. The rest of
ModernNastran is mostly translated FORTRAN 77 (1,570 of 1,855 files use modules made from COMMON
blocks), so it is useful as a reference solution, not as a source of modules.

## Comparison with arXiv:2409.07232 (WRF FSBM microphysics on GPUs)

| | Paper | MAGPARSER |
|---|---|---|
| Subject | porting one routine of a legacy code | geometry engine with CPU and offload paths |
| Shared state | large global collision arrays replaced by functions | layers are passed as arguments; module state remains in the control parser, device registry and sweep arenas |
| Work arrays | automatic arrays moved to module arrays, one `target enter data map(alloc:)` | persistent device registry with reference tracking |
| Offload | `target teams distribute parallel do collapse(3)`, `declare target` | the same constructs: 144 `target` and 60 `declare target` lines, plus CUDA sorts |
| Checking | Codee static analysis; `diffwrf`, 3 to 6 digits | exact integer geometry; digests, KLayout XOR = 0, Lean proofs of rewrite rules |
| Speed-up | 10.3x for the routine, about 2.1x for the program | 1.13x for a full Boolean run on a GB10 (275 s to 243 s, earlier measurement); GPU kernels busy about 2.5 % of the time |
| Structure | not discussed | weak point: `controlparser.f90` has 5,600 lines; `ParseControlFile` is a short loop over internal procedures (the longest has 177 lines) that share its variables |

The paper is a good source for an offload procedure: profile, remove shared state, replace automatic
arrays, collapse, compare digits. It is not a model for idiomatic Fortran or module design; it does
not discuss derived types, `do concurrent`, submodules or unit tests. What MAGPARSER can take from it
is (a) static analysis as a routine check and (b) its order of work: remove shared state before
adding directives.
