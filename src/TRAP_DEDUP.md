# Content-deduplicated trapezoid store (`trap_dedup.f90`, `TrapDedupModule`)

Goal: hold an exact any-angle result of ~1e11 trapezoids in the 128 GB of one GB10, i.e. at
<= 1.2 B per trapezoid, as a real stored set that can be decoded (whole or by row band) back to the
bit-identical canonical trapezoids. A raw `Trapezoid` is 40 B. The cold form `TrapCold`
(`trap_compact.f90`) gets 8.4 to 10.8 B/trap. Getting below about 1 B/trap needs repetition, so this
store keeps every repeated piece once.

This note covers the representation, the measured numbers, how layers, TRAPCENSUS and the GPU
would use the store, and what is still missing before 1e11 trapezoids fit in memory.

## 1. Representation

Input: any trapezoid set. A canonical, interior-disjoint sweep result is the intended input and
gives the best results. Output `TrapDedup`. Every byte it holds is counted by `TrapDedupBytes`.

1. **Clusters.** The set is split into connected components of the following relation: two
   trapezoids are related when their integer hulls `[floor x_l(Y), ceil x_r(Y)]` overlap on a row Y
   that is the bottom or top row of both (vertical closure contact, slightly conservative). The
   relation depends only on the geometry, and floor and ceil commute with integer shifts, so a
   translated copy of a region splits into translated copies of the same clusters. The partition
   only affects compression; any partition decodes exactly. Building the components takes one
   sort of 2n row events (`CompactSortPairs`) and a union-find.
2. **Exact normalisation.** A side `(ax, k, dx, dy)` of a trapezoid whose lower row is y1 is the
   lattice line through `(ax, y1-k)` with primitive direction `(dx, dy)`.
   - Translating by integers `(tx, ty)` maps its lattice points `(ax + j dx, y1 - k + j dy)` onto
     exactly the lattice points of the translated line.
   - The highest of those points at or below the new lower row `y1 + ty` is still `j = 0`.
   - So the canonical encoding (I3) of the translate is `y1+ty, y2+ty, l.ax+tx, r.ax+tx`; `k`,
     `dx` and `dy` never change.
   - Normalising subtracts `(tx, ty)` and decoding adds it back, using integers only, so the round
     trip is exact. If a field would leave int32, the cluster is kept un-normalised.
   - The translation also preserves the `trap_less` order: it adds the same constant to `y1` and
     `y2`, and to `l.ax` and `r.ax`, of every trapezoid.
   - A cluster is anchored at `(l.ax, y1)` of its first trapezoid in canonical order.

   `test_trap_dedup` checks this rule independently: it rebuilds translated sides with
   `side_from_points`.
3. **Dictionary.** Each normalised cluster is hashed (64-bit). On a hash hit the two clusters are
   compared field by field. Every distinct cluster is stored once. The clusters are concatenated
   and stored in the `TrapCold` form (delta columns, byte shuffle, zstd); their sizes are stored
   as zstd'ed varints.
4. **Placements.** Every occurrence of a cluster is a placement `(u, tx, ty)`. The placements of
   dictionary entry u are covered by three kinds of record:
   - **Pattern record** `(p, bx, by, missing list)`: u sits at `(bx, by) + m` for every member m
     of pattern p, except the members on the missing list.
     - Patterns are discovered automatically. They are the relative placement lists that occur
       exactly for at least two entries, and the 255 with the most benefit (frequency times
       length) are kept.
     - In an array, the top pattern is the instance offset list.
     - A cluster that a seam row cuts differently in a few instances is missing there, and its
       variants are stored as their own entries.
   - **Run record** `(bx, by, cnt, px, py)`: an OASIS-style arithmetic progression.
   - **Single.**

   Records are sorted by u and delta/zigzag varint coded. Each thread writes its own block of
   entries, and the stream is compressed with zstd. Interleaved records came out about 12% smaller
   than column-major ones on SDT16, because zstd matches whole repeated records.
   `MAGPARSER_DEDUP_COLMAP` overrides the layout; the layout used is stored in the store.

API:
- `TrapDedupEncode(t, n, S, status)`
- `TrapDedupDecode(S, t, n, status)`
- `TrapDedupOpen(S, V, status)`: decodes the dictionary and records into a view.
- `TrapDedupDecodeBand(V, ylo, yhi, clip, t, n)`: returns the trapezoids that meet the rows
  `ylo..yhi`, either whole or clipped exactly.
- `TrapDedupBytes(S)`
- Streaming (section 6): `TrapDedupStreamSetFrames`, `TrapDedupStreamSetSeam`, `TrapDedupStreamAppend`,
  `TrapDedupStreamFinish`; `TrapDedupWrite` / `TrapDedupRead` (binary store file, both versions).

## 2. Tests and measurements

`test_trap_dedup.exe` with no arguments runs the synthetic suite. It covers the empty set, a single
trapezoid, hand-made slanted translates, and sweep outputs of a regular array, an irregular array,
an irregular array with seam 4096 and random placement, plus coordinates near ±2^30. Every case
checks:
- the bit-exact round trip (both sides sorted canonically and compared field by field);
- whole-band decodes over a band partition;
- clipped-band decodes against `trap_clip_y` of the input.

`test_trap_dedup.exe real LIB CELL COLS ROWS GAP ROT LA LB OP [-G] [-m] [-mode global|phase|memo]
[-win r0:r1] [-k K]` computes a real result band by band (`TrapBooleanBand` plus
`TrapStitchSeams`, which equals the one-pass seam result) and runs the same checks on it. The
three modes:
- **global**: the array as placed. This is the exact global-seam result.
- **phase**: K instances keep their real seam phase `oy mod G`, but are moved side by side. Each
  keeps the trapezoids whose `y1 - oy` lies in the leaf slice `r0*G..r1*G`; this rule is relative
  to the instance, so every instance keeps the same leaf trapezoids, whole. The result is the
  global-seam content of K instances for that slice of the leaf, which is what a full array store
  holds for it.
- **memo**: the leaf result with instance-relative seams (TRAPCENSUS `-memo`) placed at the K
  offsets.

### Measured (this x86 host, 16 OpenMP threads, G = 65536, layers 65/20 x 66/20)

Every row passed the bit-exact round trip and the band checks (whole and clipped, 3 bands).
- **B/trap**: `TrapDedupBytes / n`, with everything counted.
- **TrapCold**: the existing cold form of the same set.
- **once**: fraction of the trapezoids that sit in dictionary entries placed exactly once (the
  seam-phase-specific clusters, plus the clusters that occur once in the leaf).
- **enc** and **dec**: millions of trapezoids per second.

| case | n traps | raw 40 B | TrapCold B/t | dedup B/t | uniq clusters / placements | pattern / run / single records | once | enc / dec |
|---|---|---|---|---|---|---|---|---|
| synthetic `flat_random` (60 shapes scattered, no array) | 6,016 | 40 | 10.61 | 4.89 | 314 / 2,200 | 0 / 958 / 284 | 30% | 1.8 / 12 |
| synthetic `array_irregular` (7x6, jittered integer pitch) | 6,720 | 40 | 5.95 | 0.31 | 44 / 1,848 | 44 / 0 / 0 | 0 | 2.4 / 29 |
| SDT16 1x1 0° NOT (flat leaf, Manhattan) | 1,442,039 | 40 | 1.29 | 0.80 | 262 / 1.36M | 224 / 587,882 / 65 | 0.0% | 1.1 / 22 |
| SDT16 1x1 15° NOT (flat leaf) | 4,259,987 | 40 | 9.81 | 1.18 | 20,843 / 1.36M | 21,232 / 648,916 / 17,363 | 1.5% | 1.7 / 26 |
| SDT16 1x1 30° NOT (flat leaf) | 4,259,786 | 40 | 9.54 | 1.03 | 15,216 / 1.36M | 2,656 / 670,127 / 12,024 | 1.0% | 1.8 / 26 |
| SDT16 2x2 0° NOT, global seams (exact) | 5,768,156 | 40 | 0.75 | 0.21 | 262 / 5.44M | 1.21M / 0 / 0 | 0 | 0.04 / 28 |
| SDT16 2x2 15° NOT, global seams (exact) | 17,039,629 | 40 | 9.84 | 0.38 | 56,476 / 5.44M | 1.36M / 5,721 / 44,442 | 1.04% | 0.7 / 34 |
| SDT16 2x2 30° NOT, global seams (exact) | 17,039,206 | 40 | 9.55 | 0.32 | 37,103 / 5.44M | 1.37M / 11,861 / 27,567 | 0.61% | 0.4 / 35 |
| SDT16 2x2 15° AND, global seams (exact) | 11,141,579 | 40 | 9.21 | 0.38 | 32,682 / 3.70M | 0.93M / 6,081 / 26,959 | 0.90% | 0.5 / 54 |
| SDT16 2x2 15° BNOTA, global seams (exact) | 28,402,602 | 40 | 9.88 | 0.27 | 46,566 / 5.64M | 1.41M / 4,220 / 23,661 | 0.78% | 0.4 / 39 |
| SDT16 16x16 15° NOT, phase K=16, leaf rows 8..12 G | 17,802,148 | 40 | 8.36 | 0.20 | 59,981 / 5.69M | 359,326 / 7,569 / 48,426 | 1.05% | 1.2 / 58 |
| SDT16 16x16 15° NOT, phase K=64, leaf row 8 G (*) | 17,700,243 | 40 | 8.91 | 0.149 | 58,662 / 5.73M | 92,445 / 9,483 / 48,773 | 1.06% | 0.8 / 25 |
| SDT16 16x16 15° NOT, memo K=16, leaf rows 8..12 G | 17,802,576 | 40 | 9.21 | 0.085 | 9,541 / 5.70M | 355,941 / 0 / 0 | 0 | 2.1 / 63 |
| **MW4x4 16x16 15° NOT, phase K=4**, leaf row 100 G | 6,870,228 | 40 | 9.65 | 0.500 | 37,200 / 2.17M | 543,331 / 2,913 / 23,465 | 1.19% | 1.5 / 52 |
| **MW4x4 16x16 15° NOT, phase K=8**, leaf row 100 G | 13,740,135 | 40 | 9.61 | 0.309 | 56,174 / 4.35M | 543,749 / 5,680 / 40,427 | 1.10% | 1.2 / 59 |
| **MW4x4 16x16 15° NOT, phase K=16**, leaf row 100 G | 27,480,044 | 40 | 9.53 | 0.208 | 90,797 / 8.69M | 545,366 / 13,368 / 70,222 | 0.97% | 1.1 / 43 |

(*) measured before the pattern base search used a cursor, which only lowers B/trap. This run
peaks at 13.6 GB.

Observations:
- Flat (non-arrayed) data reaches only about 1 to 1.2 B/trap at 15°/30°. Many standard-cell
  clusters repeat as exact translates even after rotation, but there is one placement record per
  cluster occurrence, about 3 B each after zstd, and the records are 75 to 85% of the store. So
  flat data does **not** reliably reach 1.2 B/trap. A genuinely non-repetitive set stays at
  TrapCold rates (8 to 11 B/trap).
- Arrays amortise both the dictionary and the records over K instances: one pattern record per
  leaf placement covers all K. What remains is the per-instance phase-specific part: about 1% of
  the trapezoids, at about 10 B/trap plus their records.
- Encoding is slow: 0.04 to 2 M traps/s. The 0° 2x2 case spends 146 s matching patterns on long
  intra-leaf lists. Decoding runs at 22 to 63 M traps/s on 16 threads. The peak encoder memory is
  about 100 B/trap, and the test driver roughly doubles it.

## 3. Where the bytes go, and the seam-phase question

The band-local snap rounding puts a hot pixel at every crossing of an edge with a seam row
`y = kG`. A cluster that crosses a seam row is therefore rounded according to its phase
`oy mod G`. In a rotated array every instance has its own phase: the offsets are
`round(R (origin + i step))`, which no seam grid aligns with. Such a cluster is a different
cluster in every instance and must be stored once per instance, at the `TrapCold` rate of about
10 B/trap. Its fraction f is about `mean cluster height / G`.

The store's cost per trapezoid is approximately

    B/trap ~= f * (c_cold + rec/cluster)              (phase-specific clusters)
            + (dict_leaf + rec_leaf) / (K * n_leaf)   (everything else, amortised over K instances)

There are three ways to make f smaller:
- **Larger G.** f falls as 1/G, and a band executor can use larger seams when it has the memory.
- **Instance-relative seams (memo semantics).** f = 0 and the store reaches `leaf/K`. The result
  is then the census definition used by `-memo`, which differs from the global-seam result by
  about 1e-8 relative area; it is not the global result.
- **Variant coding.** Store a seam-affected cluster as a delta against its unaffected
  counterpart. Only the trapezoids on the edge chains through the seam hot pixel differ. This is
  not implemented.

A seam grid aligned to the array pitch only helps 0° arrays whose pitch is a multiple of G. In
the 0° SDT16 2x2 case the two instance rows have two phases.

## 4. How the engine would use it

- **Layers.** Add a third storage state for any-angle layers: expanded traps, then `TrapCold`,
  then `TrapDedup`. Bands come from `TrapDedupDecodeBand`, so band-local consumers (band executor,
  digests, PNUM per band, MAGVIEWER tiles) never need the whole set expanded. Writing a layer
  needs the whole result, or a streaming encoder (see 5).
- **TRAPCENSUS.** Replace `-memo` counting with materialisation. Each band result goes to a
  streaming encoder: one cluster pass per band, a global dictionary hash table, and placements
  appended to that entry's list. Pattern coding then runs once at the end. Counts, areas and
  digests are then computed from the store, not from a multiplication. The digest of the stored
  set is the census digest.
- **GPU decode.** Decoding is embarrassingly parallel: one thread per (record, member)
  occurrence, a prefix sum for the output offsets, and an add of `(tx, ty)` to 4 int32 fields of
  each dictionary trapezoid. There are no predicates and no i128, so it fits
  `!$omp target teams loop`.
  - The dictionary is the only data that must be hot: for MW4x4 at 15° it is about one leaf's
    phase-independent clusters.
  - The records are a few bytes per leaf placement.
  - The phase-specific clusters stay in `TrapCold` chunks, which are decoded on demand by band.
  - Measured CPU decode is 25 to 36 M trapezoids/s on 16 threads, single pass, writing 40 B
    each.

## 5. What is missing for 1e11 in memory

**Extrapolation, not a measurement: MW4x4 ARRAY 16x16, GAP 20000, 15°, global seams, G = 65536.**
The MW4x4 phase runs store K instances of the same leaf slice. They fit
`bytes(K) = A + B*K` well: from K = 4 and 8 the model predicted 0.214 B/trap at K = 16, and
0.208 B/trap was measured. Fitting K = 8 and K = 16 gives:
- A = 2.77 MB: leaf-shared dictionary and pattern records;
- B = 0.184 MB per instance: phase-specific clusters and their records;
- the slice holds 1.7175 M trapezoids per instance.

At K = 256 this predicts (2.77 + 256 * 0.184) MB / (256 * 1.7175 M) = **0.114 B/trap**, with an
asymptote of 0.107 B/trap. That rate applies to one leaf slice (seam row 100 of about 230) and the
NOT operation. The census puts NOT for the whole array at 8.0e10 trapezoids, so 1e11 trapezoids
would take about **11 to 12 GB**. The AND and BNOTA operations behave like NOT on SDT16 2x2
(0.38 and 0.27 against 0.38 B/trap), so all three swept operations together (2.66e11) would take
about 30 to 35 GB. That is below 1.2 B/trap by a factor of about 10 and fits in a GB10's 128 GB.
- Main assumption: the slice is representative of the whole leaf.
- Also assumed: f stays near 1% at G = 65536. f was 0.97 to 1.19% here and 0.6 to 1.06% on
  SDT16.
- About 11 GB of the total is the phase-specific clusters, at about 10 B/trap in TrapCold.
- About 0.5 GB of dictionary would be hot on the GPU.
- Not yet possible: building that store needs the streaming band encoder (gap 1 below). The
  encoder as it stands needs the whole set in memory and runs at about 1 M traps/s, which would
  be about 28 h on one CPU node for 1e11.

Engineering gaps. The streaming encoder (section 6) addresses items 1 to 3.
1. **Streaming / band encoder.** Before version 2 the encoder needs the whole set in memory, about 100 B/trap
   at peak. The cluster pass has to run per band (clusters crossing a band row get joined in a
   carry-over), with a global dictionary and placements appended per entry.
2. **Encoder speed.** Encoding runs at about 1 M traps/s: a serial union-find, a serial dictionary
   insert and per-entry pattern matching. It needs a parallel union-find (or per-band components)
   and a concurrent hash table.
3. **Band index for records.** `TrapDedupDecodeBand` scans every record, which is cheap when there
   are few records per trapezoid but is O(records) per query. It needs a per-pattern y-sorted
   record index: query the window minus each member offset, then binary search.
4. **Variant coding of seam-affected clusters** (see 3). This attacks the floor f * c_cold.
5. **Hierarchy inside the leaf.** For flat non-arrayed data the records dominate: about 3 B per
   placement for scattered rotated standard cells, close to the entropy of unstructured points. A
   second-level grouping of clusters that always co-occur (cell instances) would cut the
   placements.

## 6. Streaming band encoder (version 2)

`TrapDedupStreamAppend(Z, t, n, ylo)` takes one band at a time, in increasing `ylo`. With global
seams no cluster crosses a band row. The memory is the dictionary plus the open pattern records plus
one band.
- **Global dictionary.** Each cluster is serialised canonically: varint, with zigzag fields relative
  to its anchor. It is hashed, then compared byte-exactly against an arena. New entries are sealed
  into TrapCold chunks every 4 M trapezoids.
- **Per-band clustering.** Edge discovery runs in parallel per row chunk. Then come a serial
  union-find and a parallel stable LSD radix sort (`rsort_pairs`). The thrust host sort it replaces
  took 7.5 of the 8.9 s per band.
- **Placements across bands.** `TrapDedupStreamSetFrames` gives the array offsets and the instance
  footprint. A cluster in instance k gets the base `anchor - P_k`.
  - Open records are hashed on `(u, bx, by)`. The look-up runs in parallel and the inserts
    serially.
  - Members arrive in increasing k, and the gaps are recorded.
  - A min-heap on the close row emits each record once no later member can appear.
  - A record with one member is emitted as a single.
  - Placements outside every frame become per-band AP runs or singles.
- **Records.** They are kept in zstd chunks of 32 MB raw. `TrapDedupOpen` builds a row-sorted
  index, grouped by pattern and by the bit-length of the extent, so `TrapDedupDecodeBand`
  binary-searches only the records whose rows can meet the query.
- **Files.** `TrapDedupWrite` / `TrapDedupRead` (magic `TDDP`) store either version.
- **TRAPCENSUS `-store FILE|mem`.**
  - It appends each band's per-op result.
  - On ifx the ops are encoded concurrently with nested OpenMP. nvomp 26.1 segfaults in a nested
    fork, so on nvf they run one after another.
  - At the end it decodes every band and checks count, exact area2, hsum and hxor against that
    band's census line (`STOREVERIFY`).

Measured on 2026-12-02:

| case | traps | B/trap | encode | band decode | peak RSS |
|---|---|---|---|---|---|
| SDT16 2x2 15°, G=65536, all 40 bands, 7 ops (x86, 16 threads) | 2.20e8 | 0.507 (NOT 0.394, AND 0.387, BNOTA 0.273) | 6.7 Mtps, all ops | 13–51 Mtps | 4.1 GB, whole run with census |
| same set, NOT only: v1 whole-set / v2 stream (x86) | 1.83e7 | 0.382 / 0.413 | 0.27 / 1.22 Mtps | 14.9 / 11.4 Mtps | v1 test 10.5 GB |
| MW4x4 16x16 15°, G=65536, band 2080 only, 3 ops (GB10, nvf) | 7.84e7 | 1.11 | 3.8 Mtps | 37–66 Mtps | 26.9 GB (25.7 GB is the census alone) |

- `STOREVERIFY` passed everywhere: 40 bands × 7 ops on SDT, and 3 ops on MW.
- In one MW band no pattern can close, so every record is a single.
- v2 is 8% larger than v1 on the same set, because it has one frame pattern and no cross-band run
  records.

**Extrapolation to 1e11 trapezoids per op. These are estimates, not measurements.**
- Store: the v1 phase model of section 5 gives 0.114 B/trap at K = 256. Adding about 8% for v2
  gives about 0.12 B/trap, or about 12 GB.
- Encoder state: an open record costs about 72 B (measured: 1.5 GB for 20.7 M). The open records
  are bounded by the clusters of one instance, about 1e8, so about 7 GB.
- Time: about 7 h on the GB10 at 3.8 Mtps with the ops serial, or about 4 h on x86 at 7 Mtps.
- Not run: a MW band range long enough for patterns to close. One instance pitch is about 260 bands
  at G = 65536, and the census takes about 100 s per band.
