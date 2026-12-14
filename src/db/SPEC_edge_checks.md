# Behavioural specification: sky130 periphery BEOL DRC that matches `sky130A_mr.drc`

This spec is for a clean-room implementer. It describes **what** the checker must report, as
observable input/output behaviour, so that its per-rule marker sets are identical to those of
KLayout 0.30.x running the open_pdks deck `sky130A_mr.drc` (Apache-2.0). The deck itself is a
public rule file and is quoted here where useful. Nothing here describes how any existing tool is
built internally. Treat KLayout as a black box: when this text leaves a detail open, find it by
probing (section 9).

Notation:
- Coordinates are integer database units (dbu). 1 dbu = 0.001 um. Markers are written in um.
- The manufacturing grid is 5 dbu.
- "Layer region" means the union of all shapes drawn on a layer.
- A layer region's outline consists of directed edges. Outer boundaries run clockwise and holes
  counter-clockwise, so the **interior is always on the right-hand side** of an edge. Marker edges
  keep this direction. Example: the bottom edge of a box from x=2 to x=4 at y=2 is reported as
  `(4,2;2,2)`.
- Distances are compared strictly: `< d` is a violation, `== d` is clean.

## 1. Scope and deck options

The reference run uses the deck options `feol=false beol=true offgrid=true floating_metal=false
seal=false`, with flat input (or a hierarchy flattened first).

The layers involved (GDS layer/datatype):

| layer | li1 | licon | mcon | met1 | via | met2 | via2 | met3 | via3 | met4 | via4 | met5 | areaid_ce |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GDS | 67/20 | 66/44 | 67/44 | 68/20 | 68/44 | 69/20 | 69/44 | 70/20 | 70/44 | 71/20 | 71/44 | 72/20 | 81/2 |

Assumptions:
- `areaid_ce`, `areaid_mt` and `areaid_sl` are absent. Real designs have none of them, and the
  rules that use them are out of scope.
- Every rule below must then produce exactly the deck's markers.
- Any-angle (non-Manhattan) geometry is out of scope for v1. The deck's `*_angle` rules are not
  part of the set.

## 2. Marker kinds and output conventions

Each rule produces one of four kinds of output. The kind is fixed per rule; see the table in
section 8.

- **Edge pair.** Two directed edges.
  - In a *symmetric* rule (one layer against itself: width, space), the two edges are
    interchangeable. KLayout writes such pairs as `e1|e2`, and the comparison must ignore their
    order.
  - In a *non-symmetric* rule (two inputs: enclosure, separation, and the edge-based space rules,
    see below), the first edge comes from the first input and the second from the second. KLayout
    writes them as `e1/e2`.
- **Polygon.** A whole polygon, for example:
  - a cut that is too small in area;
  - a hole;
  - the part of a cut not covered by metal;
  - a cut flagged by an adjacent-side rule.
- **Edge.** A single directed edge (cut edges that are too long, uncovered cut edges).
- **Off-grid marker.** A degenerate edge pair: both edges are the zero-length edge at the
  offending vertex, for example `(2.601,522.6;2.601,522.6)/(2.601,522.6;2.601,522.6)`.

Markers are a **set**. Identical markers, or symmetric pairs that are equal after swapping their
edges, are reported once. This matters a lot for DEF-derived layouts, which contain duplicate
identical shapes (two identical vias drawn on top of each other must not double the count).

## 3. The two-edge distance relation

All width, space, separation and enclosure checks are built on a single relation between two
directed edges A and B with threshold d.

### 3.1 Which edge pairs are candidates

The relation depends on the check type.

| check | what B must be relative to A |
|---|---|
| width | B faces A **across the interior**: B lies on A's interior side and A on B's interior side |
| space / separation | B faces A **across the exterior** |
| enclosure (A on the outer layer, B on the inner layer) | B lies on A's interior side, A lies on B's exterior side, and the two edges run in the **same** direction |

Further conditions:
- **Angle rule (Euclidean and projection metric).** A pair is examined only when the angle
  between the two edges is less than 90 degrees, with direction taken into account as appropriate
  for the check.
  - Width and space want antiparallel-ish edges; enclosure wants parallel edges.
  - **Exactly perpendicular edges are never paired.** This is why the corner-to-corner case in
    section 3.3 reports parallel edges, not an L-pair.
- **Partly on the right side is enough.** B only has to lie at least partly on the required side
  of A, and vice versa.
  - Edges that cross each other are handled by the side rule.
  - Inner edges that stick out through the outer edge are **not** an enclosure violation. That
    case is covered by the separate "not covered" rules.
  - Example: a via that sticks 5 dbu out of met2 gets an `m2.4_a` polygon but no `m2.4` edge pair.
- **Zero distance counts as a violation when the edges touch from the right side.**
  - A cut flush with its metal edge (enclosure 0) **is** reported by the enclosure rule.
  - Example (met2, via 0.15 at x=362, met2 edge also at x=362):
    `m2.4: (362,441.945;362,442.205)/(362,442;362,442.15)`.
  - Two separate polygons that only touch are merged into one polygon first (section 4), so they
    never produce a space marker of their own.

### 3.2 Euclidean metric and the reported "near parts"

A violates against B when some point of A is at Euclidean distance `< d` from the **segment** B,
endpoints included.

The reported edges are not the whole edges but their **near parts**:
- The near part of A is the set of points of A within distance `< d` of segment B. It is a
  sub-segment of A with the same direction. Geometrically it is A clipped by the "stadium" around
  B (the band of half-width d around B, with round caps).
- The near part of B is defined the same way with respect to the **original, unclipped** A.
- Clip endpoints are rounded to the nearest dbu, with halves rounded away from zero.
- A near part can collapse to a single point. Such zero-length edges are reported as they are.

Worked example 1 (enclosure, `791_m1.4`, d = 0.03):
- An mcon spans x 402.000–402.170 and y 322.000–322.170.
- Met1's left edge is at x = 401.975 (enclosure 0.025) and runs well beyond the cut in y.
- The cut's left edge is A' = (402,322)–(402,322.17). The near part of the met1 edge reaches
  sqrt(0.03² − 0.025²) = 0.016583 um beyond each cut corner: y from 321.983417 → 321.983 to
  322.186583 → 322.187.
- Marker: `(401.975,321.983;401.975,322.187)/(402,322;402,322.17)`.
- The metal edge comes first and points up, because the interior of met1 is to its right.

Worked example 2 (corner-to-corner space, `li.3`, d = 0.17):
- Two li squares 0.34 wide, offset diagonally by a gap of g = 0.12 in both x and y. The corner
  distance is 0.1697, so this is a violation.
- The lower square's top edge (y = 2.34) has near part x ∈ (162.46 − sqrt(0.17² − 0.12²), 162.34]
  = (162.3396, 162.34], which rounds to the single point (162.34, 2.34). The other edge's near part
  is the point (162.46, 2.46).
- The vertical pair (right edge of the lower square against left edge of the upper square) gives
  **the same** degenerate pair after rounding. Deduplication leaves **one** marker:
  `(162.34,2.34;162.34,2.34)|(162.46,2.46;162.46,2.46)`.

Worked example 3 (corner space, `m1.2`, d = 0.14, gap 0.095 diagonally):
- The near parts are 8 dbu long, so the horizontal pair and the vertical pair are different. Two
  markers result:
  - `(2.383,42.375;2.375,42.375)/(2.272,42.28;2.28,42.28)`
  - `(2.375,42.375;2.375,42.383)/(2.28,42.28;2.28,42.272)`
- They are written with `/` because `m1.2` is an edge-based rule (section 5.2).

Straight parallel case (`m1.1` width, wire 0.135 wide): `(324,2;322,2)|(322,2.135;324,2.135)`. The
whole facing length is reported.

### 3.3 Projection metric

Projection is used only by the adjacent-side enclosure rules (section 6.3).
- A point of A counts only if it lies within the perpendicular projection of B (the strip swept
  by B perpendicular to itself) and its distance to B's line is `< d`.
- The near parts are A and B clipped to each other's projection strips, at distance `< d`.
- There are no round caps, so corner-to-corner situations never violate.

### 3.4 Shielding (region-based checks only)

A candidate pair is dropped when a **third edge blocks it**. "Blocks" means:
- the third edge comes from the same check input and is not one of the two edges;
- it crosses (touching counts) **both** segments that join the two near parts' corresponding
  endpoints — the two "side lines" of the quadrilateral between A and B.

Typical case: a shape lying entirely between two others hides the far pair. Shielding applies to
width, to space checks on regions (li.3, ct.2, via\*.2, m5.2) and to region enclosure. It does
**not** apply to the edge-collection checks of section 5.2 (m1.2–m4.2 non-huge space, the huge
spacing rules, and via.4a/via.5a, which use `m1.edges`).

## 4. What the input "shapes" are: raw, merged, and split

This is the part that decides exact marker coordinates and counts on overlapping or polygonal
input. Fuzz seeds with `--dups` and `--polys` (section 9) exercise it heavily.

1. **Merged region.** Width, area, holes and off-grid use the merged layer region: the union of
   all shapes, with touching and overlapping shapes joined and collinear vertices removed.
   - Each width marker belongs to one merged polygon. Both edges of the pair come from that polygon.
   - Off-grid vertices are the vertices of the merged outline, holes included. Each distinct
     vertex gives one marker.

2. **Raw-shape space** (ct.2, via.2, via2.2, via3.2, via4.2, m5.2, and li.3 after step 3 below).
   The visible behaviour is as if each original input shape were checked against its neighbours
   within d:
   - The edges of the checked shape that survive are the parts of its own edges that lie on the
     outline of the union of that shape and its neighbours within d.
   - The neighbours enter as merged material.
   - Each reported pair involves at least one surviving edge piece of the checked shape.
   - Markers from different checked shapes are then deduplicated (section 2).
   - Notches are reported: two edges of the same merged polygon that face across the outside, for
     example the inner faces of a U.

   Worked example 4 (ct.2, d = 0.19), with mcon A = (0,0)–(0.17,0.17), B = (0.1,0)–(0.27,0.17)
   overlapping A, and C = (0,0.35)–(0.27,0.52), 0.18 above. KLayout reports **three** ct.2 pairs:
   - `(0,0.17;0.17,0.17)|(0.231,0.35;0,0.35)`: A's own top edge against C, near part on C.
   - `(0.1,0.17;0.27,0.17)|(0.27,0.35;0.039,0.35)`: B's own top edge against C.
   - `(0,0.17;0.27,0.17)|(0.27,0.35;0,0.35)`: C against the merged A∪B top edge.

   In the same layout, the 0.27 um edges of A∪B and of C also give four `ct.1_b` edges (section
   6.1 explains why ct.1_b sees merged cuts).

3. **li.3.** The deck runs it on `li` combined with `.or(...)`, which yields a merged region. The
   checked shapes are therefore merged li polygons, after step 4.

4. **Large-polygon splitting.** A checked polygon that is not a box is cut into smaller pieces
   before it acts as a "checked shape" in step 2, when it has
   - more than 16 vertices, **or**
   - bounding-box area more than 3× its own area.
   The pieces are produced by cutting along axis-parallel lines through polygon vertices near the
   middle of the bounding box, repeated until no piece meets either threshold. Edge pieces in
   markers are then delimited by the cuts.
   - The exact choice of cut line affects coordinates. **Pin it down by probing**, using fuzz seeds
     with `--polys`, the probes in section 9 and the fixtures `fz*.gds`/`fz*.lyrdb`.
   - Counter-example: a single 24-vertex comb facing a straight wire 0.165 away (`li.3`) still
     gives one unsplit marker, `(0,-0.165;3,-0.165)|(3,0;0,0)`. The splitting does not always show.

5. **Boolean NOT with a cover layer** (ct.4, m1.4, m2.4_a, …, and `X.not(areaid_*)`):
   - A cut shape that does not overlap the cover layer with positive area is passed through
     **unchanged**: it is not merged with other cuts, and duplicates collapse in the set.
   - Cut shapes that do overlap the cover are merged with one another, the cover is subtracted, and
     the remaining pieces are reported (split as in step 4 if they are large or sparse).
   - Consequence: with no areaid layers present, `rectVIA = via.not(areaid_mt)` is just the
     original via shapes, **unmerged**. Two overlapping vias are therefore two rectangles, not one
     non-rectangular polygon.

## 5. Spacing rules

### 5.1 Plain region space
`ct.2` 0.19, `via.2` 0.17, `via2.2` 0.20, `via3.2` 0.20, `via4.2` 0.80, `m5.2` 1.6, `li.3` 0.17:
- Euclidean space on raw shapes, as in section 4.2. li.3 uses merged and split li (section 4.3).
- Symmetric. Shielding applies.
- `via4.2` outputs the **polygon spanned by each edge pair** (the quadrilateral between the two
  near parts), not the pair itself. Example: `(242.8,322;242.8,322.8;243.595,322.8;243.595,322)`.

### 5.2 Metal space with huge-metal split (m1–m4)

From the deck, for metal M with values (s, H) = (0.14, 0.28) for met1 and met2, (0.30, 0.40) for
met3 and met4:

```
huge   = M.sized(-1.5).sized(1.5).snap(0.005) & M
nonhuge_edges = M.edges - huge            # outline pieces of M not inside/on huge
huge_edges    = huge.edges.outside_part(M.merged)   # outline pieces of huge that lie on M's outline
mX.2  : nonhuge_edges.space(s, euclidian)
mX.3  : huge_edges.separation(nonhuge_edges, H, euclidian) + huge_edges.space(H, euclidian)
```

Behaviour:
- **Opening.** Shrink by 1.5 um, then grow by 1.5 um. For Manhattan input the corners stay square
  (Minkowski with a square). The result is the material that belongs to some region at least 3 um
  wide in both directions.
- **Snap.** Each vertex coordinate is rounded to the nearest multiple of 5 dbu (sign-symmetric).
  Only off-grid input can make this matter.
- The `&` intersects with M again.
- **Edge-collection checks.** These run on edge pieces, not polygons:
  - Each piece is independent; there is no "same polygon" logic.
  - No shielding.
  - Output is non-symmetric (`/`), with the first edge coming from the first collection (or from
    either side for `space`).
  - Facing is still decided by the edge directions (interior on the right).
- `mX.3` is the union of the two results; set semantics apply.

Example (`m1.3ab`): a 3.2 um block with a 0.14 wire 0.275 to its right gives
`(85.2,45.2;85.2,42)/(85.475,42;85.475,45.2)`.

### 5.3 Width
`li.1` 0.17, `m1.1`/`m2.1` 0.14, `m3.1`/`m4.1` 0.30, `m5.1` 1.6:
- Euclidean width of each merged polygon (no splitting).
- Symmetric; shielding applies.
- This includes "necks" where two drawn shapes overlap only at a corner. A real bimc_master
  example: a 45×25 nm corner overlap of two met1 patches gives two `m1.1` markers at 0.0515.

## 6. Cut rules

### 6.1 Cut shape and size
`ct.1`, `via.1a`, `via2.1a`, `via3.1`, `via4.1` (non-rectangular):
- Every cut that is not an axis-aligned rectangle is output as a polygon.
- The deck applies this to raw cuts (`via.not(areaid_mt)` passes shapes through, see section 4.5),
  so it flags only cuts drawn as non-rectangles.

Width (`*_a`), sizes 0.17 / 0.15 / 0.20 / 0.20 / 0.80:
- `ct.1_a` is `rectMCON_peri.drc(width < 0.17)`. `via.1a_a`, `via2.1a_a`, `via3.1_a` and
  `via4.1_a` are `width(v, euclidian)`.
- Euclidean width per polygon; symmetric edge pairs.

Maximum length (`*_b`):
- `ct.1_b` and `via4.1_b` are `drc(length > v)`. `via.1a_b`, `via2.1a_b` and `via3.1_b` are
  `edges.without_length(nil, v + 1 dbu)` or `drc(length > v)`.
- Output: every outline edge **longer than** v, as an edge.
- `ct.1_b` works on `rectMCON.outside(areaid_ce)`, which yields **merged** cuts. Overlapping
  mcons therefore show the merged length (worked example 4).

### 6.2 Enclosure (Euclidean)
`791_m1.4` met1⊃mcon 0.03; `m2.4` met2⊃via 0.055; `via2.4` met2⊃via2 0.04; `m3.4` met3⊃via2 0.065;
`via3.4` met3⊃via3 0.06; `m4.3` met4⊃via3 0.065; `via4.4` met4⊃via4 0.19; `m5.3` met5⊃via4 0.31.

Form: `outer.enclosing(inner, v, euclidian)`.
- Non-symmetric: the first edge is on the metal, the second on the cut.
- A cut with no metal within v produces no enclosure marker; only the "not covered" rule fires.
- The other layer acts as merged material, and the inner shapes are the raw cuts.
- Section 3.1 covers the remaining cases: zero enclosure is reported, and a cut sticking out is
  not.

`via.4a` (met1 ⊃ via, 0.055) is special: `m1.edges.enclosing(rectVIA.drc(width == 0.15), 0.055,
euclidian)`.
- The first input is met1 **edges**, so it is an edge-collection check with no shielding.
- The second input is the set of via edges that are part of an "exact width 0.15" relation.
  Observed: a via edge belongs to it when the opposite edge of the via is **exactly** 0.15 away,
  i.e. the edge is in a width violation at 0.151 but not at 0.150.
- For a 0.15×0.15 via all four edges qualify. For a 0.15×0.30 via only the two long edges do.

### 6.3 Adjacent-side enclosure (projection)
Rules: `li.5` li⊃licon 0.08; `m1.5` met1⊃mcon 0.06; `via.5a` met1⊃via(exactly 0.15) 0.085 (met1
*edges*); `m2.5` met2⊃via 0.085; `via2.5` met2⊃via2 0.085; `via3.5` met3⊃via3 0.09.

Deck pattern:

```
e = outer.enclosing(cut, v, projection).second_edges     # violating cut-edge pieces
c = e.width(angle_limit(100.0), 1.dbu)                    # pieces that meet another piece at a corner
cut.interacting(c.polygons(1.dbu))  -> output whole cut polygon
```

Behaviour:
- A cut is flagged, and output as its **whole polygon**, when two of its violating edge pieces
  meet at a corner. That means two pieces on two perpendicular sides that touch at the shared
  vertex.
- Because the metric is projection, a side's violating piece reaches the corner only if the
  metal edge that is too close covers the cut side's projection right up to that corner.
- The "interacting" step outputs every cut shape that touches such a corner marker, so a
  duplicate cut is reported once (set semantics).

Example (`m1.5`): an mcon at (242,402)–(242.17,402.17), with met1 left and bottom edges 0.055 away
and the other sides at 0.4. Marker: `(242,402;242,402.17;242.17,402.17;242.17,402)`. At 0.06 the
layout is clean.

### 6.4 Coverage (NOT)
`ct.4` mcon−li, `m1.4` mcon−met1, `m2.4_a` via−met2, `via2.4_a` via2−met2, `m3.4_a` via2−met3,
`via3.4_a` via3−met3, `m4.3_a` via3−met4, `via4.4_a` via4−met4, `m5.3_a` via4−met5:
- Output: polygons of the cut area not covered by metal, following section 4.5.
- Example: a 0.15 via sticking 5 dbu out of met2 gives `(322,442;322,442.15;322.005,442.15;322.005,442)`.

`via.4a_a`: `rectVIA.squares.drc(width == 0.15).not(m1)` outputs **edges**.
- It takes edge pieces of square 0.15 vias that lie outside met1.
- Pieces lying exactly on the met1 boundary count as covered and are **not** output.
- Example: a via 5 dbu outside on the left gives three edges: the whole left edge plus the 5 dbu
  pieces of the top and bottom edges.

## 7. Area, holes, off-grid
- **Area.** `li.6` area < 0.0561 (`with_area(nil, 0.0561)`). `m1.6` < 0.083, `m2.6` < 0.0676,
  `m3.6` < 0.24, `m4.4a` < 0.24 and `m5.4` < 4.0 use `with_area(0..v)`.
  - All are half-open: exactly v is clean.
  - The area is that of the merged polygon with its holes subtracted.
  - The whole merged polygon is output.
- **Holes.** `m1.7` < 0.14, `m2.7` < 0.14, `m3.7` < 0.2, `m4.7` < 0.2 and `m5.7` < 0.14 are checked
  on `M.holes.with_area(0..v)`. Each hole of a merged polygon with area < v is output as a polygon.
- **Off-grid.** `X.ongrid(0.005)` for licon, li, mcon, met1, via, met2, via2, met3, via3, met4,
  via4 and met5. Rule IDs are `licon_OFFGRID`, `li_OFFGRID`, `ct_OFFGRID`, `m1_OFFGRID`,
  `via_OFFGRID`, `m2_OFFGRID`, `via2_OFFGRID`, `m3_OFFGRID`, `via3_OFFGRID`, `m4_OFFGRID`,
  `via4_OFFGRID` and `m5_OFFGRID`.
  - One degenerate-edge-pair marker per merged-outline vertex whose x or y is not a multiple of
    5 dbu.

## 8. Rule table (sky130A_mr.drc, periphery BEOL)

| rule | kind | check | value (um) |
|---|---|---|---|
| li.1 | ep sym | width, merged li | 0.17 |
| li.3 | ep sym | space, merged+split li, notches incl. | 0.17 |
| li.5 | polygon | licon with 2 adjacent sides < v (projection) | 0.08 |
| li.6 | polygon | merged li area < v | 0.0561 |
| ct.1 | polygon | non-rectangular mcon | – |
| ct.1_a | ep sym | mcon width | 0.17 |
| ct.1_b | edge | merged mcon edge length > v | 0.17 |
| ct.2 | ep sym | mcon space (raw) | 0.19 |
| ct.4 | polygon | mcon not covered by li | – |
| m1.1 | ep sym | met1 width | 0.14 |
| m1.2 | ep | non-huge met1 edge space | 0.14 |
| m1.3ab | ep | huge met1 vs all / huge vs huge | 0.28 |
| 791_m1.4 | ep | met1 ⊃ mcon (Euclidean) | 0.03 |
| m1.4 | polygon | mcon not covered by met1 | – |
| m1.5 | polygon | mcon adjacent sides | 0.06 |
| m1.6 | polygon | met1 area | 0.083 |
| m1.7 | polygon | met1 hole area | 0.14 |
| via.1a | polygon | non-rectangular via | – |
| via.1a_a | ep sym | via width | 0.15 |
| via.1a_b | edge | via edge length > v | 0.15 |
| via.2 | ep sym | via space | 0.17 |
| via.4a | ep | met1 edges ⊃ edges of 0.15 vias | 0.055 |
| via.4a_a | edge | 0.15 square via edges outside met1 | – |
| via.5a | polygon | 0.15 via adjacent sides (met1 edges) | 0.085 |
| m2.1 / m2.2 / m2.3ab | ep | as met1 | 0.14 / 0.14 / 0.28 |
| m2.4 | ep | met2 ⊃ via | 0.055 |
| m2.4_a | polygon | via not covered by met2 | – |
| m2.5 | polygon | via adjacent sides in met2 | 0.085 |
| m2.6 / m2.7 | polygon | area / hole | 0.0676 / 0.14 |
| via2.1a / _a / _b | poly / ep / edge | as via | 0.20 |
| via2.2 | ep sym | via2 space | 0.20 |
| via2.4 | ep | met2 ⊃ via2 | 0.04 |
| via2.4_a | polygon | via2 not covered by met2 | – |
| via2.5 | polygon | via2 adjacent sides in met2 | 0.085 |
| m3.1 / m3.2 / m3.3cd | ep | as met1 | 0.30 / 0.30 / 0.40 |
| m3.4 | ep | met3 ⊃ via2 | 0.065 |
| m3.4_a | polygon | via2 not covered by met3 | – |
| m3.6 / m3.7 | polygon | area / hole | 0.24 / 0.2 |
| via3.1 / _a / _b | poly / ep / edge | as via | 0.20 |
| via3.2 | ep sym | via3 space | 0.20 |
| via3.4 | ep | met3 ⊃ via3 | 0.06 |
| via3.4_a | polygon | via3 not covered by met3 | – |
| via3.5 | polygon | via3 adjacent sides in met3 | 0.09 |
| m4.1 / m4.2 / m4.5ab | ep | as met1 | 0.30 / 0.30 / 0.40 |
| m4.3 | ep | met4 ⊃ via3 | 0.065 |
| m4.3_a | polygon | via3 not covered by met4 | – |
| m4.4a / m4.7 | polygon | area / hole | 0.24 / 0.2 |
| via4.1 / _a / _b | poly / ep / edge | as via | 0.80 |
| via4.2 | polygon | via4 space, output as pair polygon | 0.80 |
| via4.4 | ep | met4 ⊃ via4 | 0.19 |
| via4.4_a | polygon | via4 not covered by met4 | – |
| m5.1 / m5.2 | ep sym | width / space (raw) | 1.6 / 1.6 |
| m5.3 | ep | met5 ⊃ via4 | 0.31 |
| m5.3_a | polygon | via4 not covered by met5 | – |
| m5.4 / m5.7 | polygon | area / hole | 4.0 / 0.14 |
| *_OFFGRID (12) | degenerate ep | merged-outline vertex off the 5 nm grid | 0.005 |

The deck line numbers are in `src/db/DRC_SKY130.md`. That file is our own table; it contains no
tool code.

## 9. Test oracles (black box)

1. **KLayout as the oracle.** KLayout 0.30.12 in docker (`hpretl/iic-osic-tools:latest`):
   `/scratch1/skoranne/PNR_EXPERIMENT/drc/kexp/kldrc.sh <in.gds|oas> <out.lyrdb> [top] [threads]`.
   - It runs the deck with the options of section 1.
   - Any probe GDS can be run through it. Writing a small layout takes about 5 lines with
     `src/regress/drc/gdsw.py`, whose `write_gds(path, top, shapes)` takes shapes as
     `(l, d, x1, y1, x2, y2)` or `(l, d, [(x, y), ...])`.
2. **Unit regression** `src/regress/drc/run_drc.py` (with `gen_drc_unit.py`).
   - 84 rules in 180 slots. Each "bad" slot misses its rule by one 5 nm step (one dbu for
     off-grid); each "ok" twin meets it exactly.
   - It checks KLayout and the implementation edge pair by edge pair (`compare_drc.py --tol 0`),
     that every bad slot is flagged and that no ok slot is.
   - Expected KLayout total: 208 markers. Per-rule counts are stored in
     `expected_klayout_counts.json`, for runs without docker.
3. **Fuzz fixtures**, 24 seeds: `kexp/fz1..fz24.gds` with KLayout's `fz*.lyrdb`.
   - Regenerate with
     `gen_drc_fuzz.py fzS.gds --seed S --n (300+137S)%1300 --size 20+(7S)%40 --polys 0.7 --dups 0.2`
     (see `kexp/fuzzloop.sh`).
   - The layouts contain random near-threshold metal, cuts, L-shaped polygons, duplicate cuts and
     about 2% off-grid vertices. Between 889 and 3593 markers per seed, about 60k in total.
4. **Comparator** `src/regress/drc/compare_drc.py <lyrdb> <csv> --tol 0`.
   - It reads the KLayout report and a CSV with one row per marker:
     `rule, bbox x1, y1, x2, y2, value, e1x1, e1y1, e1x2, e1y2, e2x1, e2y1, e2x2, e2y2` (um).
   - It compares per rule, ignoring edge order for symmetric pairs.
   - Polygon markers are compared by bounding box only. Edge and edge-pair markers are compared by
     their exact directed coordinates.
5. **Probes for section 4.** `kexp`-style mini layouts: overlapping cuts (worked example 4), a
   comb or staircase polygon with more than 16 vertices next to wires at d − 5 dbu, a polygon with
   bounding-box area more than 3× its area, duplicated identical shapes, and partial cover for the
   NOT rules. Probe layouts are in `/scratch1/skoranne/PNR_EXPERIMENT/drc/probe/`.
6. **Real designs, flattened.**
   - cr_adler: 0 markers.
   - bimc_master, from `hold_fix/zl/dnew_bimc/bimc_master_final.def` via `db_def2oas`: 2 markers,
     both `m1.1` at (203.832–204.063, 150.215–150.348).
   - Lakes: `drc/designs/<name>/<name>_flat.oas`, with the KLayout reports in `kl_flat.lyrdb`.

## 10. Clean-room findings

These points were settled by black-box observation only, for the clean-room implementation in
`drc_checks.cpp`. The sources were the sky130A_mr.drc deck run in KLayout (docker), KLayout's public
`Polygon#split` called from a probe script and observed as input/output, and the frozen fuzz
oracles `kexp/fz*.lyrdb`. Where these notes correct an earlier section, they take precedence.

### 10.1 Edge relation details
- **Collinear pairs (g = 0)** are reported only when the two projections touch or overlap. This
  holds for every check (width, space, enclosure and the edge-collection space checks). Two
  antiparallel edges on one line with a gap along the line are never a pair.
- **Shielding (section 3.4), exact form.** A third edge blocks a pair when it meets both side lines,
  where meeting the closed segment counts (endpoints included). There are two exceptions:
  - The edge meets both side lines in one and the same single point. This is the corner-touch case.
  - The edge lies on the line of A or of B. Coincident pieces from overlapping shapes never block.

### 10.2 Region enclosure (`outer.enclosing(inner, d)`; 791_m1.4, m2.4, via2.4, m3.4, via3.4, m4.3, via4.4, m5.3)
- **Inner (cut) layer: merged.** Overlapping or abutting cuts form one polygon, and their merged
  edges are the B edges. Example: two abutting vias give one 0.4-long bottom edge.
- **Outer layer: per shape, not merged.** Each outer shape contributes its own edges, minus the
  parts whose exterior side is covered by another outer shape.
  - Collinear edges of different shapes stay separate pieces, which may overlap.
  - Example: two overlapping met3 boxes with a common left x give two left-edge markers, one per
    box.
- **Interaction.** A pair is checked only when the inner merged polygon touches or overlaps the
  merged outer polygon that owns the outer piece.
  - A cut lying entirely outside the metal, even within d, gives nothing.
  - A cut abutting the metal from outside does interact. Its pairs are usually removed by
    shielding; the collinear, point-touching ones stay. Example:
    `791_m1.4 (22.01,14.43;22.04,14.43)/(22.04,14.43;22.07,14.43)`.
- **Shielding applies.** The blockers are the outer pieces plus the merged inner edges.

### 10.3 Exact width (`drc(width == w)`, via.4a / via.5a) and squares (via.4a_a)
- Computed on the **merged** cut polygon. The selected edge parts are the parts in a width relation
  at w + 1 dbu (Euclidean, shielded) minus the parts in a width relation at w.
  - Example: two overlapping 0.15 vias give the inner edges `(10.53,44.745;10.627,44.745)` and
    `(10.53,44.595;10.55,44.595)`.
- via.4a: the outer layer is the merged met1 outline (`m1.edges`). There is no shielding and no
  interaction test.
- via.4a_a: `.squares` selects merged polygons that are w × w squares. Two overlapping vias give a
  non-square polygon and no via.4a_a edges.

### 10.4 Adjacent-side enclosure (li.5, m1.5, via.5a, m2.5, via2.5, via3.5)
- The violating inner pieces are the B parts of the projection enclosure, with the same outer,
  inner and interaction model as section 10.2.
- A corner is a **convex** vertex of the merged cut where both adjacent sides have a piece reaching
  the vertex. A piece of length 0 (a single-point projection) never makes a corner.
- Output: the merged cut polygon. Overlapping cuts are reported once, as their union's polygon.

### 10.5 Non-rectangular cuts (ct.1, via.1a, via2.1a, via3.1, via4.1)
- Evaluated on the **merged** layer, with corner-touching shapes joined. Two overlapping
  rectangular vias are flagged as one non-rectangular polygon. This holds although section 4.5
  says rectVIA is unmerged.

### 10.6 NOT with an empty cover (`X.not(areaid_*)` with no areaid shapes)
- The NOT is the identity. The rule using the result then applies its own merge semantics (10.3,
  10.5).
- With a non-empty cover, cuts that do not touch the cover pass through unchanged. Cuts that
  overlap the cover are merged, the cover is subtracted, and the remainder is split as in 10.7.
  Corner-touching remainder pieces stay separate polygons.

### 10.7 Polygon splitting (li.3 merged-then-split space and NOT remainders)
- Split when the polygon is not a box and it has more than 16 vertices or its bbox area is more
  than 3× its area. Both comparisons are strict: exactly 16 vertices or exactly 3× is not split.
- **Candidates.** For each direction, the vertex coordinate strictly inside the bbox that is
  closest to the bbox centre.
  - Only **hull** vertices are used. Hole vertices count only when the hull offers none.
  - On equal distance, the first one in ring order wins. The hull starts at its lowest-left vertex
    and runs clockwise.
- **Direction.**
  1. If the bbox is more than 3× wider than tall, cut vertically. If it is more than 3× taller
     than wide, cut horizontally.
  2. Otherwise take the cut whose resulting pieces have fewer vertices in total.
  3. On a tie, cut horizontally.
  - This reproduced all 172 single-level cuts that `Polygon#split` makes on the merged li
    polygons of fz1–24.
- **Recursion.** Each resulting connected piece is split again until no piece meets the
  thresholds.
  - Pieces are connected components. Corner-touching parts are joined for merged regions (li.3)
    and separate for NOT output.
- **Ruled out.** Smaller summed bbox area, per side or per piece, and "fewer pieces first" do not
  predict the reference. They fail on 40–50 of the 172 nodes.

### 10.8 Large layouts
- Every check runs in horizontal bands with a halo and recomputes a band with a doubled halo when a
  marker or its merged polygon reaches the window edge.
- The two end bands also own markers that lie beyond the layer's y extent. For example, an
  enclosure marker on a metal edge can lie below the lowest cut.
