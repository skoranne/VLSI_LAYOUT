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
Tiers: `persian_quick` (folds 6 and 7 at 0° and 7.3°) in quick, `persian_full` in full.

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
- `BAD`: anything else.

**Judge by `ou_step`/`uo_step`, not by `ou`/`uo`.** Under snap rounding the composite is chaotic: a sub-dbu
sliver that survives one engine's first step but not the other's is blown up to about d by the second step.

Helpers:
- `kl_where.py` and `kl_stepwhere.py` locate the wide XOR pieces.
- `kl_spike_threshold*.py` measure KLayout's near-reversal rule: it does not extend the tip when |sin turn| < 0.01.
- `tip/run_tip.sh` checks the tip reach against KLayout's d*(sin h + cos h).

Examples:

    ./run_morph.sh OUT persian/*.oas persian_shadow/*.oas dxfout/*.oas
    SEL=66/20,65/20,67/20,68/20,69/20 DISTS="0.05 0.1 0.3" ./run_morph.sh OUT clips/SDT16S_R0*_W*.oas

The results of the 2026-12-01 sweep (43 designs) are in the commit message that added this section.
