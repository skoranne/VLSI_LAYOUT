# Computing on compressed geometry (`fix/low-memory`)

Goal: MAGPARSER's working set should be a small multiple of the compressed (compact) store of
the design, not of its expanded `Box` arrays. The direction is *homomorphic* evaluation on the
encoding: `op(enc(A), enc(B)) = enc(op(A, B))` without ever decoding whole layers. This is
not cryptographic FHE; it means computing directly on (pieces of) the encoded form.

This note records what the engine does today, what was measured on MW4x4, and the path to
full compressed-domain computation. Numbers: section 5.

## 1. Representations

| form | where | cost | notes |
|---|---|---|---|
| `Box` (x1,y1,x2,y2 int32) | `Layer%layer_boxes` | 16 B/box + R-tree (~2 B/box) + PNum table (8 B/box) | what every kernel reads |
| `CompactLayer` cold | `compact_layer.f90` | measured 2.0 to 9 B/box (sect. 5) | key = Morton(centre-sum / grid) << sbits \| shape id; sorted; 128-key blocks, frame-of-reference bit packing, one MBR per block; exact duplicates removed |
| multi-part compact | `Layer%cextra` | same | banded outputs above 400M boxes keep their band parts |
| `TrapCold` | `trap_compact.f90` | 8.4 to 10.8 B/trap | zstd of delta columns, any-angle trapezoids |
| `TrapDedup` | `trap_dedup.f90`, `TRAP_DEDUP.md` | 0.1 to 1.2 B/trap | translation-orbit dictionary + pattern/run/single placement records |

The compact form is a *group-structured* code already: the shape table is the quotient of the
box set by translations (a box = translation of a shape prototype), the Morton key orders the
translations so that block MBRs are a spatial index, and deltas inside a block are small.
`TrapDedup` goes one level up: clusters of trapezoids are quotiented by the integer
translation group and their placements are coded as orbits (patterns = repeated placement
lists, runs = arithmetic progressions, i.e. a cyclic subgroup, RLE).

## 2. What runs on the compressed form today

Three exactness classes:

- **E1, exact by construction (owner-band / block-local).** The result is the same multiset of
  boxes as the unbanded op, so digests are bit-identical.
- **E2, exact as a region, different decomposition.** Band seams split polygons; the region
  (area, XOR = 0) is identical, the box decomposition differs. Existing banded Booleans.
- **E3, metadata only.** Answered from the code's header / block index without decoding boxes.

| operation | form | class | since |
|---|---|---|---|
| `+ * @ ~ ! ^`, `OR2`, `AND2` (inputs > 2 bands) | `BandedRun`: decode band (+halo) of each operand, run the unchanged kernel, clip, re-encode the band part, merge parts | E2 | before |
| `GROW`, `SHRINK`, `SIZE` (> 2 bands) | `BandedRun` with halo = amount | E2 | before |
| `INTERACT` (A healed) | `BandedRun`, whole A boxes, de-duplicated at merge | E1 | before |
| every selector, when A and B are unions of translated copies (arrayed dies, repeated macros) | `OrbitSelect`: cells cut at empty gaps, copies proven to be exact translates, the kernel runs on one copy, the result is replicated | E1 | this branch |
| every other selector: `NOT_INTERACT CUT NOT_CUT TOUCH NOT_TOUCH INSIDE NOT_INSIDE OUTSIDE NOT_OUTSIDE EQUAL NOT_EQUAL DISJOINT NOT_DISJOINT MEET NOT_MEET OVERLAPS NOT_OVERLAPS COVERS NOT_COVERS COVEREDBY NOT_COVEREDBY CONTAINS NOT_CONTAINS` | `BandedSelect`: A boxes partitioned by owner band (band holding y1), each decided once against the B boxes within 2 units | E1 | this branch |
| the 8 edge selectors `INSIDE_EDGE ... NOT_COINCIDENT_OUTSIDE_EDGE` | `BandedSelect` (bands planned for the 4x edge output) | E1 | this branch |
| `ASSERT_ZERO` | box count of the code | E3 | this branch |
| `A * B` with an empty operand | count, no decode | E3 | this branch |
| `LAYER_DIGEST` (n, area, hsum, hxor) | block-streamed decode, nothing materialised | E1 | this branch |
| layer / design extent | union of block MBRs | E3 | before |
| load of a MAG design | one KLBIN layer at a time: load, PNum/heal, measure, encode | exact | this branch |
| flush | one layer decoded at a time by the writer | exact | this branch |

Still expanded (whole layer decoded while the op runs, then kept within the compact budget,
`MAGPARSER_COMPACT_BUDGET_GB`, default 16):
Booleans/morphology whose inputs are below 2 bands (96M boxes: on MW4x4 every op on `diff`
alone, e.g. `diff ^ diff`, `diff GROW`), `COPY`, `MERGE`, `EXTENT` of Box layers, keyword `AND`
(self-overlap), `GRID`, `XOR`/`ANDNOT` keywords, any-angle trapezoid ops (trapezoid bands are
their own engine), and the writers (one layer at a time).

Why E2 cannot simply be extended downwards: banding a Boolean that is unbanded today changes
its box decomposition, and box-level selectors downstream depend on the decomposition
(`ctr-engine-semantics`), so results would change. The owner-band rule avoids that for
selectors because they never cut a box.

### Why owner-band selection is exact
Every selector decides an A box (or each of its four edges) from the B boxes that touch the
closed A box; edge selectors also probe points one unit across an edge. So the decision for an
A box depends only on B within distance 1 of it. Band k gets the A boxes with `y1` in
`[edge(k-1), edge(k))` (each box exactly once) and the B boxes meeting
`[ymin - 2, ymax + 2]` of those A boxes, which contains every B box that can influence them.
The kernel is unchanged and keeps or emits whole boxes, so the union of the band outputs is
the unbanded output multiset. The compact code de-duplicates; if any band or the merge would
drop a duplicate, `BandedSelect` discards its result and the unbanded op runs. A must already
be healed (the unbanded op would heal it and select from the healed boxes).

### Representation is not always neutral
Exactness classes E1 and E3 do not depend on how operands are stored. E2 does: `TilePlan` puts
the band seams at quantiles of y samples taken from the operands' current form (every 128th
box of an expanded layer, the block MBRs of a compact one). So whether an operand is compact
or expanded when a banded op runs changes the seams and therefore the output decomposition
(never the region). A smaller compact budget compacts more operands earlier: in the sdt16oas
study a 2 GB budget changed the box count of two FRAMENOT outputs (equal area). The default
budget stays at 16 GB for that reason. Making the plan representation-independent (sample the
same canonical quantity in both forms) would remove this coupling at the cost of a one-time
digest change, and is a prerequisite for budgets below the working set.

## 3. Group structure of layout data

- **Translations (Z^2).** Standard cells, arrays and repeated macros are translates. A box
  layer is a union of orbits `{b + t : t in T_b}` of a lattice or of a finite translation set.
  The compact code factors out the shape (translation of a prototype); `TrapDedup` factors out
  whole clusters and their placement sets. On MW4x4 (a 4x4 array of Microwatt, pitch
  (3 010 000, 3 600 000) dbu, recovered from the data by the mode of same-shape difference
  vectors) every layer is a union of 16-element orbits of the lattice subgroup
  `{(i px, j py) : 0 <= i, j < 4}` (sect. 5).
- **Point group D4** (rotations by 90 degrees and mirrors). Manhattan cells are placed in the 8
  orientations (sky130 rows alternate N / FS). A box set is closed under D4 action, shapes map
  to shapes with (w, h) swapped under the rotations, and Morton keys of centre sums transform by
  bit permutation (swap x/y interleave) and negation, so a D4-quotiented dictionary is a further
  2x to 8x on cell-heavy layers. Not implemented.
- **Equivariance.** For an isometry g of the lattice: every region Boolean, every selector and
  `ASSERT_ZERO` commute with g: `op(gA, gB) = g op(A, B)`. `GROW/SHRINK` with amounts (E,N,W,S)
  commute with translations and map to `GROW` with permuted amounts under D4. Edge selectors
  commute with translations and permute the edge labels under D4.

## 4. Path to full compressed-domain computation

1. **Done (this branch):** no op on MW4x4's large layers expands a whole layer; the selectors
   and edge selectors run band by band with exact results; the budget evicts by next use and
   is lossless; load and flush hold one layer at a time; digests work on the code.
2. **Orbit execution (selectors done, Booleans planned).** `OrbitSelect` (band_exec.f90) is the
   first operator that computes on the group quotient: it finds the cells (gaps in the padded
   x / y coverage of A u B), proves `A_c = A_1 + t_c` and `B_c = B_1 + t_c` exactly by comparing
   compact codes, runs the unchanged kernel once on `(A_1, B_1)` and emits `C_1 + t_c` per cell.
   Any failed premise falls back to the banded or unbanded op, so results never change.
   Exact here because selectors keep or emit whole boxes and decide them from B within 2 units,
   and cells are > 4 units apart. Its reach is limited by upstream ops that are *not*
   translation-equivariant in their box decomposition: the frame-grid kernels
   (`CalculateFrameFunction1/2`, the load-time heal of large layers) cut boxes at grid lines placed
   relative to the layer's bounding box, and banded ops cut at count quantiles, so the copies of
   such an output are equal as regions but not as box sets, and the orbit proof (correctly) fails.
   Making those cuts lattice-aligned (grid lines at multiples of a fixed pitch from the origin)
   would make every op equivariant, at the price of a one-time change of decompositions
   (digests) that this branch was not allowed to make.
   Original plan text, still the route for Booleans: If the operands are unions of the same orbits
   `A = U_t (A0 + t)`, `B = U_t (B0 + t)` and the copies are farther apart than the op's halo,
   then `op(A, B) = U_t (op(A0, B0) + t)` exactly, decomposition included for E1 ops: compute
   once on the orbit representative and emit the placement list. Where copies are closer than
   the halo, the seam zone (boxes within halo of another copy) must be computed directly and
   the representative's result restricted to the interior. Steps: (a) orbit detection on the
   compact store (same-shape difference-vector mode, as `orbit.py` does, then verify
   membership masks); (b) a `CompactOrbitLayer` = dictionary code + lattice + per-box membership
   mask; (c) owner-band selectors and E2 Booleans on the dictionary with seam bands; (d)
   digests from (dictionary digest, placements) without expansion (the digest is additive
   over boxes, hsum/hxor need the translated boxes, so decode the dictionary once per placement
   block, never the whole layer).
3. **Entropy coding of the code (planned, measured gain in sect. 5).** The frame-of-reference
   packing is a fixed-width code per block; coding the deltas with zstd (or rANS on the
   bit-width classes) shrinks the store by the measured factor at a decode cost; keep FOR for
   hot layers and entropy-code cold layers.
4. **Key-space operations (planned).** Translation of a compact layer is dilated-integer
   addition on Morton keys (`(k | ~mask) + d` per interleaved field) and needs no decode; D4
   mirrors are bit permutations plus a re-sort; window queries are block-MBR culling;
   `EXTENT`, counts and emptiness are header reads.
5. **Remaining whole-layer expansions** (sect. 2 list): give `XOR`/`ANDNOT`/`COPY`/`MERGE`
   keyword paths the same banded dispatch as their operator forms, and make the writers emit
   from the compact code block by block.

## 5. Measurements (MW4x4: Microwatt stepped 4 x 4)

### Bytes per box by representation
Raw KLBIN input boxes, exact duplicates removed (as the compact code does). "compact (FOR)"
models `CompactPack` on the raw input boxes (per 128-key block: base, width, MBR, packed deltas);
the engine encodes the healed layers, whose decomposition is less regular (see the engine
numbers below). "varint+zstd" entropy-codes the same sorted key
deltas. "orbit" quotients by the 4 x 4 translation lattice (pitch 3 010 000 x 3 600 000 dbu,
found by `wt_lowmem_tools/compress/orbit.py` as the mode of same-shape difference vectors):
a dictionary of one box per orbit plus a membership mask per orbit. Every box of every layer
measured lies in a full 16-element orbit (one distinct mask), so the members cost nothing.

| layer | boxes | Box | compact (FOR) | varint+zstd-19 | orbit, dict FOR | orbit, dict zstd |
|---|---|---|---|---|---|---|
| diff (65/20) | 38.9M | 16 | 4.21 | 1.57 | 0.263 | 0.106 |
| poly (66/20) | 121.2M | 16 | 4.03 | 1.12 | 0.252 | 0.069 |
| li1 (67/20) | 205.5M | 16 | 4.19 | 1.41 | 0.262 | 0.087 |
| met1 (68/20) | 111.4M | 16 | 4.58 | 2.08 | 0.286 | 0.131 |
| met2 (69/20) | 30.0M | 16 | 4.79 | 2.99 | 0.300 | 0.200 |

So on this design: entropy coding of the existing code gains 1.6x to 3.6x, the orbit quotient
16x (exactly the group order), and both together 24x to 58x over the compact code (80x to 230x
over `Box`). The orbit gain is a property of the data (arrays); the entropy gain is generic.
The trapezoid analogue (`TrapDedup`, any-angle) is 0.1 to 1.2 B/trap vs 8.4 to 10.8 for TrapCold.

Engine numbers for the same layers after load (healed), from the `COMPACT layer` lines of the run:

| layer | boxes after heal | grid | shapes | B/box |
|---|---|---|---|---|
| diff | 39.2M | 1 | 16 569 | 5.43 |
| poly | 121.6M | 1 | 18 578 | 5.25 |
| li1 | 163.9M | 1 | 47 248 | 5.30 |
| met1 | 81.8M | 1 | 47 557 | 5.52 |
| met2 | 30.5M | 1 | 36 835 | 5.64 |

The input is on a 5-unit centre grid with a few hundred to 13 000 shapes; after the load-time
heal the grid is 1 and there are 2 to 30 times more shapes. The heal's frame grid
(`CalculateFrameFunction1`) cuts boxes at lines placed relative to the layer's bounding box, off
the manufacturing grid and not at the same place in each copy. That costs about 1 B/box of
compact code and destroys the translation-orbit structure that the raw data has (sect. 2,
orbit execution). A lattice-aligned frame grid (lines at multiples of a pitch that is a multiple
of the layer grid, anchored at 0) would keep both; it changes decompositions, hence digests, so
it is left as the first step of the plan rather than done here.
