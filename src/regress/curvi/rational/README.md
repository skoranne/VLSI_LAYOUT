# Exact rational golden for OVERUNDER / UNDEROVER

`run_rational.sh [WORKDIR]` builds 8 small cases, runs MAGPARSER and KLayout on them, and checks
both against an **exact** result computed with rational arithmetic (`cgal_morph_gold`, CGAL Epeck).
The exit status is the number of tube failures of MAGPARSER's GROW, SHRINK and fused
OVERUNDER / UNDEROVER (the plain chains `SHRINK(GROW)` / `GROW(SHRINK)` are reported but not counted).

**Sizing rule.** The golden uses the standard chamfered offset, which is KLayout `Region.sized`
mode 2 and also what the MAGPARSER collar builds. GROW(X, d) is X united with:

- an offset quad for every edge;
- at every convex corner, one of:
  - a miter (turn <= 90 deg): `v + d (n1+n2)/(1+n1.n2)`;
  - a chamfer (turn > 90 deg): `v + d(n1+t1)` and `v + d(n2-t2)`;
  - nothing, when |sin turn| < 1/100 (near reversal).

SHRINK(X, d) = F \ GROW(F \ X). OU = SHRINK(GROW(A)) and UO = GROW(SHRINK(A)) are both computed from
the *exact* intermediate. Nothing is ever rounded.

**Keeping it rational.** A unit normal is rational only when the edge length is rational. `gen_cases.py`
therefore builds inputs whose edges stay rational in every intermediate:

- bars in the Pythagorean directions (4,3)/5 and (-3,4)/5;
- curvilinear lenses with vertices on an integer circle at angles 2a, where a has a rational unit vector.
  A chord between 2a and 2b points along a+b+90 deg, which is a product of rational unit vectors. The
  tip chamfer is perpendicular to the lens axis.

A lens is also rotated by (4,3)/5 to make a rosette with concave crossings.

If an irrational edge does appear, the tool reports it and exits 4.

**Cases**

| case | what | d (dbu) |
|---|---|---|
| gap_open / gap_close | two parallel 400-dbu bars, gap 200.2 / 199.8 dbu | 100 |
| slot_open / slot_close | the same gaps as a slot (U shape) | 100 |
| lens | 6 vertices per arc, chamfered tips | 1000, 20000 |
| rosette | three lenses (0, atan 3/4, 90 deg), concave corners where they cross | 500, 2000 |

**Candidates**

- `ours`: MAGPARSER's exact loop export.
- `kl`: KLayout's own steps.
- `klst`: KLayout's second step applied to our intermediate.
- `fused`: MAGPARSER's fused `OVERUNDER` / `UNDEROVER` (`exec run d:L = X OVERUNDER nothing d`), see below.

**Tube check.** C must lie inside E (+) [-H,H]^2, and E (-) [-H,H]^2 must lie inside C.

- One step uses H = 1. Collar vertices are rounded (1/2), then the union is snap rounded (1/2).
  Where two offset edges cross at a small angle, rounding their end points moves the crossing by much
  more than 1/2, but every rounded piece stays inside the 1/2 tube of its exact piece.
- A chain of two steps uses H = 2.

## Results (2026-12-01)

- **GROW, SHRINK and UNDEROVER:** pass on every case, for both MAGPARSER and KLayout.
- **OVERUNDER:** fails only where the exact gap is *just wider* than 2d. Two failure modes, both
  reproduced here:
  1. **Sub-dbu gap closed.** `gap_open`: the exact GROW leaves a 0.2-dbu gap. MAGPARSER's
     snap-rounded union closes it, which is allowed for one step (inside the H = 1 tube). SHRINK then
     turns it into a 200-dbu-wide bridge of 0.3 Mdbu^2. KLayout keeps the two grown bars as separate
     polygons, so its composite is exact here. On `slot_open` (one polygon) KLayout closes the gap as
     well, with the same 0.27 Mdbu^2 bridge.
  2. **Short-edge direction amplified.** On a 16x finer grid (`SCALE=16`) the gap survives (3.2 units)
     and `gap_open` passes. `slot_open` still fails, identically in both tools. The 3.2-unit end of the
     sliver is a very short edge, and rounding changes its direction. The second step offsets it by d,
     which tilts the slot bottom.

Both modes come from rounding the intermediate to the grid. They are not sizing errors, since every
single step passes. Composing on a k-times finer grid (or with an exact intermediate) reduces mode 1 to
gaps under 1/k dbu, and reduces mode 2 roughly by k.

## Fused OVERUNDER / UNDEROVER (2026-12-02)

The fix for both modes: `X OVERUNDER nothing d` and `X UNDEROVER nothing d` (any-angle and box layers)
run both steps on a k-times finer grid and round only the final result (`TrapMorphPair` in
`src/trap_morph.f90`). A is magnified exactly (vertices times k), both steps use k*d, and the result is
brought back by rounding every vertex to the nearest dbu followed by one snap-rounded union. k is the
largest power of two up to `MAGPARSER_MORPH_FUSE_K` (default 1024; 1 = the plain chain) with
k * (extent + 2d + 4) <= 2^30 - 1, the exact-predicate coordinate limit.

The finer grid exposed one more amplifier, now fixed in the fused ops: a **snap kink**. Next to the
lens tip of the rosette's exact SHRINK, the fine-grid intermediate had the edge (-6,-3) where the true
edge is (-6,-3.5) (a slanted edge snapped through a hot pixel). The mode-2 cut of the tip was built
from that 4-degree-off edge and turned with it: 14,000 dbu^2 outside the tube at d = 500. In the second
step of a fused op the collar loops of the intermediate now drop a vertex that is within 1 unit of the chord of its neighbours, turns by less than 30 deg
and has one edge at least 4 times shorter than the other (>= 10); the triangle (prev, v, next) is added
to the collar, so GROW = A OR C and SHRINK = A NOT C move by at most 1 unit. Real 1-unit jogs (90 deg)
and staircases (both edges short) are kept. The rule is not applied to a layer as given: done in every
GROW/SHRINK it broke 36 single-step checks of the KLayout design sweep, because on a lattice polygon that
really has the kink KLayout (and the exact sizing of that polygon) builds the cut from it.

Results, default k = 1024: **0 tube failures on all 8 cases, at scale 1 and at SCALE=16**
(`fused ou` / `fused uo` all PASS). The plain chain still fails gap_open and slot_open (as does KLayout).
The fused results are also closer to the exact area everywhere (lens d=1000 UO: |dA| 589,177 -> 186 dbu^2).

k sweep of the fused OVERUNDER (tube violation out+in, dbu^2):

| k | 1 | 2 | 4 | 8-64 | 128 | 256 | 512+ |
|---|---|---|---|---|---|---|---|
| gap_open | 301,358 | 301,358 | 0 | 0 | 0 | 0 | 0 |
| slot_open | 271,895 | 271,895 | 271,895 | 18,915 | 787 | 123 | 0 |

slot_open is the hard case: the end of its 0.2-dbu sliver is an edge 0.2k units long whose rounded
direction the second step offsets by d, so the error falls like d/(0.2k) and is inside H = 2 from
k = 512. Default 1024 leaves a factor 2 of margin.

    ./run_rational.sh WORK            # dbu grid
    SCALE=16 ./run_rational.sh WORK16 # same geometry, 16x finer grid
    MAGPARSER_MORPH_FUSE_K=1 ./run_rational.sh WORK1   # fused ops degrade to the plain chain
    ./ksweep.sh WORK slot_open_d100 1 2 4 8 16 32 64 128 256 512 1024   # the k table above
