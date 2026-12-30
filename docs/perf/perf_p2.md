# P2 (compacttrap): compact trapezoid storage and exact banded any-angle Booleans

> The banded Boolean described here (`AnyAngleBandedBoolean`, `MAGPARSER_AA_BAND_PAR`) was replaced by
> `src/band_boolean.f90`; see [perf_memory_anyangle.md](perf_memory_anyangle.md).

Agent P2, branch `perf/p2_compacttrap` (from `perf/engine-performance` @ 7962342), plan phase P5
(plan section 6, "Compact layers, banding, memory").

## 1. What was slow / big (measured on the base binary)

* **Peak memory of one any-angle Boolean grows linearly with the operands.** `AnyAngleBoolean`
  feeds both operands' polygons to one `TrapBooleanPolygons` call: edges, snap-rounding grid,
  hot pixels, fragments, sweep arenas and raw trapezoids of the whole layer pair exist at once
  (`measured: +166 to +177 MB above the load peak for a 1.9M x 2.1M-trapezoid OR at n=120, the same at n=240; 2.8 GB peak RSS for SDT16S_R030 with 10.4M and 11.3M trapezoid operands`). The only banded mode (`MAGPARSER_TRAP_SEAM_GRID` +
  `_BAND_ROWS`, plan D3) adds hot seam rows, so its *geometry differs* from the one-pass result.
* **Idle trapezoid layers at rest** were 40 B/trapezoid warm and 4.0 to 6.7 B/trapezoid cold
  (zstd `TrapCold`, trap_compact.f90); the cold form has no spatial index (whole-layer decode
  only).

## 2. What changed

| file:routine | change |
|---|---|
| `src/compact_trap.f90` (new, `CompactTrapModule`) | `CompactTrapEncode/Decode/DecodeWindow`: per-layer slope dictionary of primitive (dx, dy); translation-invariant shape = (h, left slope id, l%k, right slope id, r%k, anchor width w = r%ax - l%ax); key = morton(l%ax - ox, y1 - oy); pieces sorted by (key, shape id), 128-piece blocks with exact per-block MBR, FOR-packed key deltas and shape-id offsets (`CompactSortPairs` for every sort). When shapes do not repeat (nshape*4 > n) the six shape columns are FOR-packed inline per block instead of a shape table. Decode is exact; `canonical=.true.` restores the canonical order of `TrapMergeModule::canon_sort` (`CompactTrapCanonSort`, same key and tie order), so a canonical layer comes back record for record. Window decode touches only blocks whose MBR meets the window. |
| `src/test_compact_trap.f90` (new, in `make check`) | round trip (multiset, both modes, and record for record in canonical order) over random sets with extreme slopes (dx, dy up to 2^30), coordinates near ±2^30, 0/1/127/128/129/300k pieces, duplicates, a 64x64 translated array, `TrapMergePolygons` output; window decode vs brute force; range rejection (status 2). |
| `src/anyangle_ops.f90:AnyAngleBandedBoolean`, `aa_band_one` | exact banded A op B (below). `var anyangle_band N` / `MAGPARSER_AA_BAND_EDGES=N` (about N polygon vertices per band; default 0 = off). `MAGPARSER_AA_BAND_PAR=K` bands at a time (default min(8, threads)). `MAGPARSER_AA_BAND_CHECK=1` also runs the one-pass Boolean and compares record for record (`AABANDCHECK PASS/FAIL`; FAIL fails the op). `MAGPARSER_AA_PROFILE=1/2` per op / per band profile. |
| `src/design.f90:TrapLayerCold/TrapLayerWarm` (+ `TrapLayerColdBytes`, `TrapLayerDecodeCopy`, `TrapColdFormSet`; Layer fields `is_tcompact`, `tcomp`) | idle trapezoid layers can go cold as `CompactTrap`: `var anyangle_compact 0|1|2` / `MAGPARSER_AA_COMPACT` (0 zstd = default and unchanged, 1 CompactTrap, 2 the smaller of the two). CompactTrap is used only when the layer is in canonical order (so the warm-up reproduces it exactly); otherwise zstd. `CopyLayer`, `ClearLayer`, the digest and the memory report handle both forms. |
| `src/controlparser.f90` (minimal) | `var anyangle_band`, `var anyangle_compact`; memory report counts either cold form. |
| `src/check.mk`, `src/DEPENDENCIES.txt` | `test_compact_trap.exe` in `CHECK_UNIT` (rule in check.mk, so all three makefiles build it); new module edges (`check_deps.py`: 0 missing). |
| `src/regress/perf/p2/` | `run.sh` (regression), `bandeq.ctr.in`, `gen_rot.py` (rotated-array inputs via klayout), `bench.sh` + `bench.ctr.in` (watchdog'd memory/time runs). |

### Exact banding: why a 1-dbu halo is not enough, and what is exact

Hobby snap rounding replaces an edge by the polyline through the centres of the hot pixels it
meets. The part of an edge inside a band therefore depends on the nearest hot pixels on that
edge *outside* the band, which can be anywhere along the edge: a crossing 500 rows below the band
moves the edge's last segment before the band. A 1-dbu halo (plan text) reproduces the one-pass
result only with seam rows (the existing D3 mode, which changes the geometry). The exact rule
used here:

1. `S` = polygons whose rows meet the band rows `[lo, hi]`; `W` = hull of their rows.
2. `L` = all polygons (of A and B) whose rows meet `[W.lo - 1, W.hi + 1]`.
3. One-pass `TrapBooleanPolygons` on `L`; keep its trapezoids clipped to `[lo, hi]`
   (`trap_clip_y` re-anchors `k`, no rounding).
4. Join bands across band rows (`TrapStitchSeams`, band rows are multiples of the band height)
   and put the result in canonical order (`CompactTrapCanonSort`).

Every hot pixel of an edge of `S` lies within its rows ±1/2 and is a vertex or a crossing of edges
whose rows reach it, so all of them are edges of `L`; extra edges only add hot pixels that are
global hot pixels too. So every edge reaching the band gets exactly its global snapped path, a
snapped path stays inside its edge's rows, and inside `[lo, hi]` the fragments and the swept
region equal the one-pass ones. `L` consists of whole polygons, so its windings are consistent on
every row (an edge-level selection made the sweep's consistency checks fire below/above the band:
that was tried and dropped). Canonical maximal trapezoids depend only on the region, so after
the seam stitch the banded result is the one-pass result bit for bit, in the same order.

Cost model: a polygon taller than a band is processed by every band it reaches
(`sum_band_edges / edges` in the profile line); a long edge spanning the whole design pulls the
whole design into every band (correct, but no memory gain; see the `long` wires of
`gen_rot.py`, where max_band_edges = all edges).

## 3. Results

Machine: GB10 shared with 4 other perf agents; load average 155 to 223 (20 cores; other agents running test suites and MAGPARSER jobs) during the runs (20 cores), so
times are noisy: medians of 3 interleaved runs, growth ratios more meaningful than absolutes.

### 3.1 Memory at rest (bytes per trapezoid)

Encoded with `MAGPARSER_AA_COMPACT=2` (both forms built, the smaller kept; the INFO line is printed with
`MAGPARSER_PHASE_TIMERS=1`), budget forced to 0 so every idle layer of 65536 or more trapezoids goes cold.
Input: `gen_rot.py` 45-degree rotated arrays (`rot_45_short.oas`), n x n cells. Encoding is
deterministic, so one run per size.

| layer (n = array side) | trapezoids | warm (raw) | zstd TrapCold (before) | CompactTrap (after) | shapes |
|---|---:|---:|---:|---:|---:|
| L1, n=60 | 162,000 | 40 B | 5.45 B | **4.17 B** | 465 |
| L2, n=60 | 220,578 | 40 B | 5.62 B | **4.23 B** | 614 |
| A OR B, n=60 | 474,900 | 40 B | 6.71 B | **4.28 B** | 1593 |
| A AND B, n=60 | 99,709 | 40 B | **3.96 B** | 4.35 B | 289 |
| A XOR B, n=60 | 531,529 | 40 B | 6.52 B | **4.25 B** | 1510 |
| A AND B, n=240 | 1,599,082 | 40 B | 4.27 B | **4.22 B** | 289 |
| L1, n=240 | 2,592,000 | 40 B | 5.64 B | **4.04 B** | 469 |
| L2, n=240 | 3,529,357 | 40 B | 5.62 B | **4.11 B** | 614 |
| A NOT B, n=240 | 3,994,497 | 40 B | 5.59 B | **4.16 B** | 714 |
| A OR B, n=240 | 7,602,000 | 40 B | 6.64 B | **4.15 B** | 1613 |
| A XOR B, n=240 | 8,510,362 | 40 B | 6.51 B | **4.14 B** | 1525 |

CompactTrap is 4.0 to 4.4 B/trapezoid at every size, i.e. 9.4 to 10x smaller than the warm array.
On the larger, more varied layers it is 26 to 38% smaller than zstd. zstd wins on small layers with
very few shapes (A AND B at n=60). On random, non-repeating shapes (unit test, `inline` mode),
CompactTrap is about 9.7 B/trapezoid against zstd's 8.7, so mode 2 falls back to zstd there.
CompactTrap also keeps a per-block MBR index (`CompactTrapDecodeWindow`), which zstd does not have.
The SDT16S_R030 and R045 at-rest runs (64 layers) were killed by the shared-machine watchdog
(MemAvailable fell below 30 GB because of other jobs) before reaching their cold phase, so the
table uses the synthetic arrays only.

### 3.2 Peak memory and time of banded vs one-pass Booleans

`bench.sh`: one OR and one XOR of L1, L2 per run, measured as maximum RSS (`/usr/bin/time`) and per-op
seconds. `none` = load only (the peak the operations add to). Runs were interleaved (none, one-pass,
band K=1, band K=8, then the next size). Several runs were killed by the watchdog because *other* jobs
pushed MemAvailable under 30 GB (rc 143); the "runs" column counts only the completed ones, and a
value of the form a / b shows two runs, so the median of 3 is not available everywhere.

| input | config | runs | max RSS MB | RSS above load-only | OR s | XOR s |
|---|---|---:|---:|---:|---:|---:|
| n=60 (0.16M + 0.22M traps) | load only | 1 | 449 | - | - | - |
| | one pass | 1 | 484 | +35 | 1.17 | 0.53 |
| | band 200k, K=1 | 1 | 452 | +3 | 1.89 | 1.46 |
| | band 200k, K=8 | 1 | 550 | +101 | 4.41 | 1.30 |
| n=120 (0.65M + 0.88M) | load only | 2 | 521 / 517 | - | - | - |
| | one pass | 2 | 698 / 685 | **+172** | 3.56 / 5.36 | 2.85 / 7.11 |
| | band 200k, K=1 | 2 | 523 / 508 | **~0** | 10.5 / 9.5 | 7.6 / 9.7 |
| | band 200k, K=8 | 2 | 840 / 838 | +320 | 3.9 / 3.5 | 5.6 / 3.8 |
| n=240 (2.6M + 3.5M) | load only | 2 | 1069 / 1089 | - | - | - |
| | one pass | 1 | 1245 | **+166** | 7.9 | 7.7 |
| | band 200k, K=8 | 1 | 1021 | below load peak | 14.9 | 12.7 |
| SDT16S_R030 L1 x L2 (10.4M + 11.3M traps, 6.7M edges) | one pass | 1 | 2798 | | 22.5 | 19.1 |
| | band 500k, K=8 (15 bands) | 2 | 2877 / 2818 | | 13.6 / 14.5 | 12.8 / 16.8 |

Load average was 155 to 223 on 20 cores, so the times are only rough (shown as single values or pairs).
What the table shows:

* The one-pass transient grows with the operands (+35, +172 and +166 MB over the load peak; at n=240
  the load phase itself peaks higher). Banded with K=1 adds nothing measurable at n=60 and n=120: the
  working set is one band (`max_band_edges` about 200k vertices), whatever the layer size. This is
  the property that lets very large any-angle layers stream.
* K=8 bands at a time multiply the band working set by 8: +100 to +320 MB here. With a band target of
  200k it is *more* than one pass at these sizes. For memory, use K=1 or a smaller target with K=8. K=8
  is for time: it was at least as fast as one pass on SDT16S_R030, because every band runs serial
  snap rounding and sweeping with less contention. K=1 is 2 to 3x slower than one pass on this
  loaded machine (each band's parallel regions run on a thread pool the other agents already
  saturate).
* SDT16S_R030 at band 500k: 15 bands, max band 0.83M of 6.72M edges, `sum_band_edges/edges` = 1.08
  (8% of the edges repeated across bands). Peak RSS is set by the load and the input polygons
  (`layer_polys`, both operands whole), not by the Boolean, so banding does not lower it there.
  Lowering that part needs streaming inputs (section 6).

## 4. Correctness evidence

| check | result |
|---|---|
| `test_compact_trap.exe` (new) at OMP_NUM_THREADS=1 and 20 | PASS (multiset and canonical-order round trip, both modes, window decode, range rejection) |
| `regress/perf/p2/run.sh` (K=1 build, and again with K=8 default) | **P2 failures: 0**. Band equality for OR, AND, NOT and XOR on 30- and 45-degree rotated arrays, with 18 and 5 bands: `AABANDCHECK PASS` (record for record against one pass), the `ASSERT_ZERO` XOR of banded vs one-pass, equal digests (n, area, hsum, hxor) and equal PNUM MEASURE lines. Cold forms: CompactTrap (14 layers) vs zstd give identical digests and measures |
| AABANDCHECK on rot_30 with long wires (every band holds almost all edges), K=1 and K=8 | PASS |
| SDT16S_R030 banded (500k, 15 bands) vs one pass | identical trapezoid counts (10,405,289 and 11,332,470) |
| quick tier, `--modes cpu,gpu`, compared with base (7962342) | 57 PASS, 1 FAIL, 6 XFAIL, the same as base. The FAIL is `snapround_quick`, because TRAPFIG.exe is not built, in both. `compare`: **0 case(s) differ/regress** |
| RICTCMP (part of `persian_quick` in the quick tier) | PASS. TRAP vs RICT bit-identical on every pair |
| rational gold (copy of goldrun, new TRAPBOOL.exe) | **12/12** (`GOLD summary pass=12 fail=0`) |
| `make -f Makefile.nvf check` | PASS (`check_rc=0`): check-deps, check-unit 0 failures (includes test_compact_trap), check-db and fuzz 0, check-review W1-W5 0 |
| test_trapmerge / test_trapbool / test_trapscan, 1 and 20 threads | PASS at 1 thread. At 20 threads the first run (1800 s timeout, load 160-220) timed out for trapmerge and trapbool, and trapscan failed only its timing check ("banded tall edge time ratio 9.2 < 9"). A rerun with a 5400 s timeout: all three rc=0. None of them exercise code changed here |
| `tools/check_deps.py .` | 0 missing |

Default behaviour: `anyangle_band` and `anyangle_compact` both default to 0, which takes the old code paths. The new
code is reached only through these knobs. The remaining change on the default path is in `design.f90`: `ClearLayer`
and `CopyLayer` also handle a CompactTrap layer, which is a no-op when none exists.

## 5. Risks

* Banding is off by default (`anyangle_band 0`), and so is the CompactTrap cold form
  (`anyangle_compact 0`): default behaviour and outputs are unchanged (quick tier 0 differences).
* Banded results equal one-pass results by construction and by test (AABANDCHECK on every op in
  the regression, K = 1 and 8); the argument depends on `TrapBooleanPolygons` being canonical
  (output depends only on the region) and on Hobby SR semantics; a future change of the snap
  rule (e.g. P1's work) must keep `regress/perf/p2/run.sh` green.
* `MAGPARSER_AA_BAND_PAR=K > 1` calls the engine from K threads at once (inner regions serial);
  the engine is re-entrant (own sweep arenas inside parallel regions, `trap_gpu_mode` stays on
  the CPU in a parallel region). Memory is K band working sets.
* CompactTrap is lossless but is used for a layer only in canonical order; non-canonical layers
  keep the zstd form. Limits: n < 2^30 pieces and anchor ranges < 2^31 (status 2 → zstd).

## 6. What is left

* A row-windowed sweep in `trap_merge.f90` (P1 owns it): `TrapSweepUnion(..., rlo, rhi)` would
  let a band sweep only its rows (today the band's polygons are swept over their full height and
  clipped), cutting the `sum_band_edges` overhead.
* Long edges: compute only the nearest hot pixels outside the band per long edge (a global pass
  over long edges) instead of pulling whole polygons into the band.
* Streaming inputs: operands are still materialised as whole-layer polygon arrays
  (`layer_polys`); per-band extraction from CompactTrap blocks (`CompactTrapDecodeWindow`) needs
  polygon reconstruction per window (trapezoid corners are off-lattice).
* `.traps` sidecar / backing files for trapezoid layers (plan: later work); GPU block decode.
* Full MW_R030/R045 runs: not run. The rule allows them only with MemAvailable > 50 GB, and it stayed at 30 to 54 GB, with other
agents' runs triggering the 30 GB watchdog even for 1 GB jobs. The full MW_R045 (about 66M trapezoids) would
also be over the 6 GB RSS limit at the load stage, without any Boolean. The scaled-down synthetic arrays (to
8.5M trapezoids per layer) and SDT16S_R030 (11M) give the growth ratios instead.
