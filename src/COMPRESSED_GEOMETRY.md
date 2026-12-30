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
| every selector and `+ * @ ~ ! ^`, when A and B are unions of translated copies (arrayed dies, repeated macros; `MAGPARSER_ORBIT=1`) | `OrbitSelect`: cells cut at empty gaps, copies proven to be exact translates, the kernel runs on one copy, the result is replicated | E1 | this branch |
| every other selector: `NOT_INTERACT CUT NOT_CUT TOUCH NOT_TOUCH INSIDE NOT_INSIDE OUTSIDE NOT_OUTSIDE EQUAL NOT_EQUAL DISJOINT NOT_DISJOINT MEET NOT_MEET OVERLAPS NOT_OVERLAPS COVERS NOT_COVERS COVEREDBY NOT_COVEREDBY CONTAINS NOT_CONTAINS` | `BandedSelect`: A boxes partitioned by owner band (band holding y1), each decided once against the B boxes within 2 units | E1 | this branch |
| the 8 edge selectors `INSIDE_EDGE ... NOT_COINCIDENT_OUTSIDE_EDGE` | `BandedSelect`, multiset parts: the shared edge of two abutting boxes is emitted once per box, so the output is a multiset; each band's output is split by multiplicity (`CompactEncodeLevels`: one key computation and one sort, the r-th member of each run of equal keys goes to level r) and every level stays a separate compact part of the layer (`Layer%cextra`), never merged. `MAGPARSER_SELECT_MULTISET=0` restores the `Box`-array output | E1 | `fix/low-memory-2` |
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
2. **Orbit execution (selectors and Booleans; `MAGPARSER_ORBIT=1`).** `OrbitSelect` (band_exec.f90) is the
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
   Since 2026-12-29 the frame grids follow the copies (`CreateGrid(..., aligned=.true.)`,
   `aligned_axis` in `design_impl.f90`): the long gaps in the layer's x and y projections separate
   cells; with at least as many cells as tiles the tile lines are gap middles (no box is cut), with
   fewer every cell is cut at its own lowest coordinate + j * W. Translated copies are then cut at the
   same places, so the load-time heal keeps them equal as box sets and the proof holds. A layer
   without gaps keeps the grid over its bounding box. The box digests (n, hsum, hxor) of layers
   with gaps changed once; areas did not. `MAGPARSER_GRID_ALIGN=0` gives the earlier grid.
   Booleans (`+ * @ ~ ! ^` on two healed box layers) run through the same routine
   (`OrbitSelect(..., band_op=)`): `TileApply` on cell 1, the result replicated and left unhealed
   like a banded result. Expanded operands are proved in one pass (`orbit_prove`: boxes to cells, each
   cell sorted and compared with cell 1) and give an expanded result; compact ones go cell by cell
   through the codes, which rescans the blocks per cell. Measured on rhel8-A, 16 threads, 8 x 8 copies,
   4.8 M boxes: OR, NOT and XOR together 1.35 s against 2.91 s without orbits. Still cut without regard to the copies: band edges (`TilePlan`, count
   quantiles) of layers above two bands. Regression: `regress/orbit/run_orbit_regression.sh`
   (4 x 3 flat array with shuffled shapes: every Boolean on one copy of 12, results == KLayout;
   one odd copy: no orbit taken).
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

### MW4x4 edge section (`MW_4x4_EDGE.ctr`, spark GB10, CPU mode)
Header, `g_poly = poly GROW`, the CONTAINS/COVEREDBY selectors and the 8 edge selectors of
MW_4x4_SELFTEST with their asserts (27 digests, identical to the full-run baseline in every row).
m1 = master before this work (2a24360), n6 = edge selectors banded with a `Box`-array output,
n7 = multiset compact parts (e35c783), n8 = n7 with one encode per band (b4f7a85).

| run | threads | section peak | edge-op HWM | 8 edge ops, sum | wall |
|---|---|---|---|---|---|
| m1 | 20 | 20.85 GB | 13.6 to 20.85 GB | 880 s | 1139 s |
| n6 | 20 | 16.91 GB | 9.5 to 16.9 GB | 1225 s | 1606 s |
| n7 | 20 | 9.26 GB (load) | 3.6 to 8.1 GB | 1510 s | 1835 s |
| n8 | 20 | 9.34 GB (load) | 3.6 to 6.2 GB | 1255 s | 1482 s |
| n6 | 1 | 16.76 GB | 9.1 to 16.8 GB | 4544 s | 5480 s |
| n7 | 1 | 8.88 GB (load) | 3.3 to 7.8 GB | 4958 s | 5935 s |

The edge ops with an empty output (OUTSIDE_EDGE and friends) cost the same in n7 and n8; the
ones that emit all 486.4M edges cost about 105 s more than an empty one in n7 (a second key pass,
pair sort and re-encode per multiplicity level) and 20 to 30 s more in n8. The remaining gap to m1
(62 to 117 s for an empty-output op unbanded, 134 to 159 s banded) is the band extraction of
13 bands; it buys the drop from 20.85 GB to 6.2 GB. Times on the shared host vary by up to 2x
between identical ops (n6: 98 to 200 s for the same empty-output work).

Earlier spark MW measurements ran single-threaded: `run_magparser.sh` took
`sysctl -n hw.ncpu || echo 1`, and Linux has a `sysctl` binary without `hw.ncpu`. Fixed in
c86d0f2 (nproc first). The 25 to 32 s per edge op of the old x86 2a24360 log is not comparable:
in that run `g_poly` (GROW) came out empty (84 of its 113 digests are empty), so the edge
selectors never queried an R-tree.

## 6. Block backend and FHE readiness

Real FHE (BFV/BGV/TFHE, e.g. through OpenFHE) is a future requirement. Nothing is encrypted
today; the code is arranged so that a scheme drops into the same stores without restructuring.

### Two layers, kept apart

| layer | module | form | who uses it |
|---|---|---|---|
| (a) computable block form | `geom_backend.f90` (`GeomBackendModule`) | `GeomBlock`: 128 fixed-width integer lanes + header (scheme, count, width, base); in the store: FOR payload per block, header arrays resident | every compressed-domain op: block decode/encode in `CompactPack`/`CompactUnpack`/`CompactDecodeBlocks` (and through them banded/orbit ops, digests, flush), lane arithmetic, key translation, merge network |
| (b) at-rest entropy form | `compact_entropy.f90` (`CompactEntropyModule`) | pages of whole blocks (default 256 blocks = 32 768 keys), `zstd(varint(deltas))`, `zoff`/`zraw` page index | storage only: `CompactFreeze`/`CompactThaw`, driven by the entropy tier in `controlparser.f90` |

Ops take (a), never (b): the decoders stop if handed a frozen layer, and the line loop thaws
every layer a line reads before it runs. Freezing keeps the header (count, base, bit offset,
width, MBR, shape table) resident, so band planning, extents and counts never thaw anything
and the band seams do not depend on whether a layer is frozen.

### Block format and scheme tag

Per block k of a `CompactLayer` (header arrays are public metadata):

| field | type | meaning |
|---|---|---|
| `scheme` | int32 (per store) | 0 plain; 1 `fhe_bfv`, 2 `fhe_bgv`, 3 `fhe_tfhe` reserved |
| `n`, `nblk` | int64 | keys, blocks (`count` of block k = 128 except the last) |
| `blk_base(k)` | int64 | first key of the block |
| `blk_width(k)` | int8 | delta width in bits |
| `blk_bitoff(k)` | int64 | offset of the block's payload |
| `blk_mbr(k)` | Box | block MBR (spatial index) |
| payload | `packed(:)` bits / ciphertext | plain: `count-1` deltas of `width` bits; FHE: one ciphertext of 128 slots |
| at rest | `zbuf`, `zoff(np+1)`, `zraw(np)`, `zpage`, `npacked` | entropy pages of whole blocks when `frozen` |

The scheme id is carried by `CompactLayer%scheme`, `TrapDedup%scheme` (dictionary geometry)
and the CLW1 wire header (flags bits 8..15; old readers saw 0 there, and `CompactWire.jl`
refuses non-zero). An encrypted store therefore sits in the same `Layer`, multi-part
(`cextra`), band and wire containers. A binary without a scheme's backend stops with a
message (`gb_require_plain`) instead of misreading ciphertext as keys.

### Backend interface (plain backend implemented)

| op | signature | data-oblivious? |
|---|---|---|
| `gb_encode_block` | sorted keys(1:cnt) -> block (delta lanes, width) | yes: fixed 128-lane loop, masked lanes |
| `gb_decode_block` | block -> keys(1:128) | yes: fixed-length prefix sum |
| `gb_pack_payload` / `gb_unpack_payload` | block <-> FOR bits at an offset | yes: trip count = public count; double shift + width mask instead of a branch |
| `gb_add`, `gb_sub` | lane-wise | yes |
| `gb_lt_mask`, `gb_select`, `gb_min`, `gb_max` | compare to 0/-1 masks, select by mask | yes |
| `gb_translate_keys` | Morton keys + (dqx, dqy) by dilated-integer addition | yes (lane-wise); result is unsorted |
| `gb_merge_sorted` | two sorted 128-lane blocks -> 256 sorted lanes | yes: bitonic network, fixed compare-exchange pattern |
| `gb_require_plain`, `gb_scheme_name` | scheme dispatch | n/a |

Dispatch is an integer `select case` on the scheme tag, not `class(...)`, to keep OpenMP hot
paths free of polymorphism.

### Inherently data-dependent steps and what FHE would need

| step | where | FHE replacement |
|---|---|---|
| sorting keys | `CompactEncode` (thrust/radix sort), re-sort after translation, `CompactMergeParts` | sorting networks (bitonic / odd-even merge, O(n log^2 n) compare-exchanges); `gb_merge_sorted` is the building block |
| duplicate removal, compaction of selected boxes | `dedup_sorted`, selector outputs | keep fixed-size blocks with a validity-mask lane; oblivious compaction only at decryption |
| variable delta width (FOR) | `blk_width` leaks the gap distribution | fixed width per scheme (the slot width) |
| block skipping by MBR, R-tree descent | `TileExtract`, `extract_owned`, kernels | MBRs public (default) or a full scan of all blocks |
| band planning by y quantiles | `TilePlan` | public header metadata, or a fixed grid of bands |
| sweep-line / PNum event order, Boolean merges | `CalculateFrameFunction*`, `pnummerge.f90`, Boost | oblivious sort of events + padding to fixed event counts; region ops as lane-wise min/max on interval endpoints |
| output size of selectors / Booleans | all ops | pad to whole blocks, validity mask |

A plain integer slot of BFV/BGV holds values mod t; 62-bit keys exceed common t, so an FHE
backend would encrypt (qx, qy, shape id) lanes separately (or split keys into limbs) and use
TFHE radix integers or BGV with a 32+ bit plaintext modulus for compare/select.

### Orbit (group) layer above the blocks

Orbit encoding stays structural: a dictionary of orbit representatives (blocks of the
computable form) plus placement runs (lattice vectors, RLE / arithmetic progressions, as in
`TrapDedup` and `OrbitSelect`). In an encrypted version the representatives' geometry is
encrypted block by block; the placement lattice is kept public by default (it is the array
structure of the design, and keeping it public lets translation be applied as plaintext-
ciphertext addition with `gb_translate_keys` semantics), and can be encrypted at the cost of
data-oblivious replication (every placement applied to every representative, masked).

### FHE-readiness checklist (what slides in where)

1. Add a backend module per scheme behind the `gb_*` interface (same names, scheme-tagged
   blocks); extend `gb_require_plain` into a `select case` dispatch. No caller changes.
2. Payload: store one ciphertext handle per block in place of the `packed` bit range (the
   header arrays and `blk_bitoff` indexing stay); `CompactBytes` counts ciphertext bytes.
3. Wire/spill: CLW1 already carries the scheme in its header; add a payload form for
   ciphertext blocks. `CompactWire.jl` needs the matching reader.
4. Entropy layer: unchanged in role; for ciphertexts it serialises blocks (ciphertexts do
   not compress, so the tier would only move them to disk).
5. Replace the data-dependent steps in the table above, starting with sorting (network
   merge exists) and fixed-width FOR.
6. `TrapDedup`: encrypt dictionary trapezoids; placement records stay in the clear (policy
   above).

### Measurements (backend and entropy tier)

`test_geom_backend.exe` (x86 rhel8-A, SMALL_SDT layers, 1 thread): branch-free payload unpack
4.4 to 5.5 ms vs 4.0 to 5.1 ms for the previous branching unpack on 1.7M to 2.1M keys (about
+8 % on that kernel alone, which is a small part of a Box decode). Freeze 40 to 52 ns/key,
thaw 36 to 42 ns/key single-threaded; both run in parallel over pages. Bytes per box including
the resident headers: poly 3.81 -> 2.49, li1 3.99 -> 3.20, met1 4.50 -> 3.35, diff 3.85 ->
2.87, met2 4.81 -> 3.99. A random synthetic layer does not compress and is left unfrozen.

SMALL_SDT selftest (113 digests, identical in every mode): entropy budget 0 (freeze everything
not read by the current line) vs off: peak RSS 450 -> 387 MB, 32 freezes and 21 thaws costing
0.58 s of 22 s. With forced banding (MAGPARSER_BAND_BOXES=300000): 545 -> 489 MB, digests equal
to the banded baseline.
