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
