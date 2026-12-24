# Curvilinear stress designs

## Persian ornament (rational compass-and-straightedge construction)

`gen_persian.py OUTDIR [--fold 6,8,10,12] [--rot 0,7.3] [--prime 5,13,17,29] [--tol 1] ...`
generates one multi-layer design per (fold, rotation) pair. Each design is written as:

- an exact DXF, with CIRCLEs and closed LWPOLYLINEs made of rational-bulge arcs;
- an independent flattening (`.loops.json`, which becomes `.oas` via `kl_persian_oas.py`);
- the exact area per layer (`.truth.json`).

**Rational construction.** The divided circle of unity is the integer circle x²+y²=R0², where
R0 is a product of primes ≡ 1 (mod 4). The default R0 = 5·13·17·29 = 32045 dbu, which gives
324 lattice points.

- The n-fold division picks, for each angle, the nearest integer point lying *exactly* on that circle.
- Concentric harmonics j·U_k lie exactly on the circle of radius j·R0.
- Every arc runs between integer grid points and has a rational bulge, so its centre and radius² are rational.
- Every compass incidence is exact in Z. Examples: petals pinch at the centre, and grid points lie on harmonic circles.

| L | name | construction |
|---|------|--------------|
| 1 | ROSETTE | n lens petals from O to P_k meeting in an n-fold pinch at O (Seed of Life) |
| 2 | SHAMSEH | scalloped medallion (2n outward lobes), scalloped hole, curved star, circular eye (depth 0..3) |
| 3 | GIRIH_A | curved-Girih strapwork: a band of a 2n-point star with undulating arcs |
| 4 | GIRIH_B | the same band rotated by π/2n, giving dense arc-arc crossings with L3 |
| 5 | ISLIMI | spiral scroll ribbons of tangent arcs with shrinking radius; chirality alternates |
| 6/7 | KNOT_E/O | rings on even/odd grid points that interlock across the two layers |
| 8 | HARMONIC | nested concentric integer circles (depth 0..7) whose radii are shared with other layers' grid points |
| 9 | SHADOW | the SHAMSEH band again; in the OASIS it is flattened with a different chord count, so the two polylines cross at tiny angles; in the DXF the arcs are identical |

Within one layer, loops are disjoint or nested; the generator verifies this on the flattening.
Overlaps occur only between layers.

`run_persian.sh [--quick] [--fold F] [--rot R] [--out DIR]` runs these checks:

1. **Generator vs truth.** |A_flat − A_exact| ≤ perimeter·(tol+½).
2. **DXF reader.** `db_dxf2oas` must match the independent flattening within tol+1 dbu.
3. **MAGPARSER on the DXF.** `decl design x = f.dxf` must equal `db_dxf2oas` exactly, layer by layer.
4. **Booleans on both inputs.** OR/AND/NOT/XOR on 11 overlapping layer pairs, run on the DXF and on
   the OASIS (`var anyangle 1`), must match KLayout within 2 dbu.
5. **RICTCMP.** TRAP and RICT must produce bit-identical results on every pair, with 2 insertion orders.

Environment variables: `MAGPARSER_EXE`, `DXF2OAS_EXE`, `RICTCMP_EXE`. The exit status is the number of failures.
Tiers: `persian_c2` (`--c2`, below) and `persian_quick` (folds 6 and 7 at 0° and 7.3°) in quick, `persian_full` in full.

## Curvature-continuous (C2) curves

`c2_nurbs.f90` (`C2NurbsModule`) stores a closed smooth curve as a periodic cubic NURBS with simple knots:
one control point and one knot interval per span, 12 bytes (16 rational). Position, tangent and curvature
are continuous for any control points, so rounding them to 2^-q dbu cannot break it. A Bezier chain has
that property only until its points are rounded.

- `c2_fit`: lines and arcs (`--curvi` output of `db_dxf2oas`) to C2 curves within a tolerance. A corner
  cannot be C2, so it is rounded with radius `-round` first; with `-round 0` a corner is refused.
- `c2_flatten`: polygon with a given chord error and evenly spread vertices.
- `c2_write_dxf`: one clamped SPLINE per loop (KLayout does not read periodic splines, flag 11).

    db_dxf2oas IN.dxf X.oas --curvi IN.curvi
    C2CURVE.exe IN.curvi [-tol 0.25] [-round 100] [-flat 1] [-dxf OUT.dxf] [-compare]

`run_persian.sh --c2` rounds and refits every design, checks continuity and distance with scipy
(`gen_c2_persian.py`), and runs the checks above on the result. Unit test: `test_c2_nurbs.exe`.

Fold 8, 7.3 deg, 50 loops, corners rounded to 100 dbu, tolerance 0.25 dbu, one thread (`-compare`):

| method | segments | bytes | max error, dbu | largest kink, rad | curvature jump, 1/um | time, ms |
|---|---|---|---|---|---|---|
| PostScript arcs, one per quadrant | 596 | 14304 | 222 | 1e-4 | 10 | 0.03 |
| PostScript arcs, split to tolerance | 1164 | 27936 | 0.21 | 1e-4 | 10 | 0.2 |
| Schneider fit (Inkscape's algorithm) | 6261 | 150264 | 1.9 | 4e-4 | 10 | 80 |
| C2 NURBS | 9024 | 108696 | 0.24 | 1e-11 | 2e-9 | 180 |

| flattening, chord error 1 dbu | vertices | time, ms |
|---|---|---|
| Ghostscript 2^k steps | 150736 | 1.2 - 2.3 |
| cairo halving | 146408 | 7 - 8 |
| C2, even density | 81509 | 5 - 8 |

Times are averages of three runs on a shared, busy machine, good to about a factor of 1.5. These rows are Fortran versions of the published algorithms. `compare_tracers.py` runs the real programs:
Ghostscript's `arc` makes 4 segments and is off by 227 dbu on an 833 um circle; potrace is off by about one pixel
(100 - 200 dbu at 8000 x 8000).

**When not to use it.** Arcs split to tolerance need a quarter of the memory and no fit. C2 is worth it only
where the curvature must be continuous. The fit costs far more than either PostScript method.

## Morphology and BBOX NOT curve (`run_morph.sh`)

`run_morph.sh OUT design.oas...` runs these operations with `var anyangle 1`, for every layer A of every design:

| op | CTR | golden |
|---|---|---|
| BBOX NOT curve | `bn = B @ A`, where B is the drawn bbox on layer L+100; also the bbox from `A EXTENT nothing` | **exact**, because the curve loops become hole cycles of the box and no new vertices appear. Checks: `bn ^ KL(B-A) = 0`, `bn * A = 0`, `(bn + A) ^ B = 0`, `EXTENT(A) ^ B = 0`, `(EXTENT @ A) ^ bn = 0` |
| GROW / SHRINK d | `A GROW d`, `A SHRINK d` | KLayout `sized(+-d)` (mode 2): the part of the XOR wider than 1 dbu must be 0 |
| OVERUNDER / UNDEROVER | `ou = g SHRINK d`, `uo = s GROW d` | `ou`/`uo`: KLayout's full composite. `ou_step`/`uo_step`: KLayout's second step applied to *our* intermediate |
| identities | `A @ g`, `s @ A`, `A @ ou`, `uo @ A`, `uo @ ou`, and the duality `SHRINK(A) == F @ GROW(F @ A)` | `ASSERT_THIN 1` (residue thinner than 2 dbu); the widths are in `idw.log` |

Verdicts in kl.log:
- `OK`: exact for bn; for the other ops, the XOR is nowhere wider than 1 dbu (wide1 = 0).
- `THIN`: bn is not exact, but its XOR is nowhere wider than 2 dbu. This happens only when the raw input
  shapes overlap (see the `input_overlap` INFO line): their union has off-grid intersection points.
- `ENV` (g, s, ou_step and uo_step only): the strict check fails, but the result lies inside the KLayout envelope
  `op(X sized -1) <= ours <= op(X sized +1)`, allowing 1 dbu. Here op is the operation (monotone) and X is its input.
  This is the 1-dbu uncertainty of snap rounding. KLayout's merge of our exact trapezoid output moves sub-dbu
  features by up to 1 dbu, and not consistently: the same 1-dbu ear is kept on one side of a symmetric design
  and dropped on the mirrored side, and a 99 dbu² needle gap between two trapezoids is filled. Sizing then
  turns that 1-dbu move into a difference about d in size. A real corner bug, such as a wrong tip reach or a
  kink notch, still fails the envelope.
- `BAD`: anything else; when the envelope was tried, the line also gives `env_wide1`.

**Reading our output.** `run_morph.sh` runs MAGPARSER with `MAGPARSER_OAS_LOOPS=1`: every any-angle output
layer is written as the engine's exact boundary loops (outer loops on datatype 0, hole loops on datatype 1)
instead of trapezoids, so KLayout's own merge (which moves sub-dbu features by 1 dbu, see above) never touches
our result. Loops never cross, so the layer is their **even-odd** fill: `kl_loops.py:loops_region` (KLayout's
`merged(false, k)` keeps wrap count >= max(k,1), so the odd counts are k = 1, 3, 5, ...). "Outer NOT holes" is
wrong: it deletes islands inside holes. `loops_shifted(o, +-1)` moves every loop by 1 dbu before any merge;
it gives the envelope bounds when the input X is one of our loop files.

**References.**
- `g`, `s`: KLayout `sized(+-d)` of *our exact union* of A (`L<n>_A.oas` = B * A, written by the CTR), after
  the engine's micro-ear rule. `g_raw`, `s_raw`: against KLayout's own merge of the raw shapes; informational,
  because on overlapping rotated shapes the two merges round off-grid intersections differently.
- `ou_step`, `uo_step`: KLayout's second step applied to our intermediate g / s, same ear rule.

The micro-ear rule (`kl_ears.py`, the same as `drop_micro_ears` in `trap_morph.f90`): drop a vertex whose two
edges are both at most 2 dbu long, whose |cross| is at most 1, and whose turn exceeds 90 degrees (dot < 0).
Without the turn condition the gentle 1-dbu steps of rounded tips would be removed too. (A sub-dbu hole rule
was tried and reverted: it made things worse.)

**Judge by `ou_step`/`uo_step`, not by `ou`/`uo`.** Under snap rounding the composite is chaotic: a sub-dbu
sliver that survives one engine's first step but not the other's is blown up to about d by the second step.

Helpers:
- `kl_where.py` and `kl_stepwhere.py` locate the wide XOR pieces.
- `kl_spike_threshold*.py` measure KLayout's near-reversal rule: it does not extend the tip when |sin turn| < 0.01.
- `tip/run_tip.sh` checks the tip reach against KLayout's d*(sin h + cos h).

Examples:

    ./run_morph.sh OUT persian/*.oas persian_shadow/*.oas dxfout/*.oas
    SEL=66/20,65/20,67/20,68/20,69/20 DISTS="0.05 0.1 0.3" ./run_morph.sh OUT clips/SDT16S_R0*_W*.oas

Results of the 2026-12-01 sweep (42 designs, 2544 single-step checks, 1 BAD), the figures, and an explanation of
every corner case: chapter "Morphology on Curvilinear Designs" of `ANYANGLE_ENGINE_GUIDE.pdf`
(`docs/anyangle/ch04b_morph_validation.tex`, data in `docs/anyangle/figs/morph/`).
