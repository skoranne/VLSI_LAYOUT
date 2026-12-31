# src/db regressions

## db-level (R/W/R + KLayout XOR)
- `xor_regression.sh [--quick]`: builds `db` tools and runs byte-identical R/W/R + KLayout XOR checks.
  - GDSII: `src/ovlp_sq.gds` (if real/binary), klayout-converted GDS.
  - OASIS: db-generated gear, klayout-generated gear ref, and external files under `/scratch1/...` (SDT/MW4x4*) when present; `--quick` skips `MW4x4_FLAT.oas` (459M).
  - Requires: bash, C++ toolchain, `klayout` (optional but used for XOR/refs when available).

```sh
bash src/db/regressions/xor_regression.sh --quick
```

## Building with and without the GPU engine
- `build_switch/run_build_switch.sh`: `make -C db` after a build with another configuration (`GPU_FLAT`, flags)
  compiles again, and the library holds the right engine. Stand-in compilers, takes a second.

## The multibeam writer (`multibeam/`)
- `run_multibeam_regression.sh [workdir]`: needs KLayout, numpy and scipy. `tiled_check.py WRITER WORKDIR` alone
  checks `tiled=1` without KLayout.

## MAGPARSER CTR regressions (OASIS/GDSII direct frontend)
Run with a fully built MAGPARSER (e.g. `make -C src -f Makefile.ifx` or `Makefile.nvf` on target host):
- `SDT_oasis.ctr`: equivalent flow to `src/SDT.ctr` but loads `/scratch1/.../SMALL_SDT/SDT_16.oas` via OASIS frontend (layers `65:20 diff, 66:20 poly, 67:20 li1, 68:20 met1`) and runs the same boolean/size/XOR/ASSERT_ZERO checks.
- `MW4x4_HIER_oasis.ctr`: OASIS direct-frontend regression on `/scratch1/.../MW4x4_HIER.oas` with boolean/size/XOR/ASSERT_ZERO checks.
- `hier_ovlp.ctr`, `hier_soc.ctr`: a design loaded with its hierarchy and flat holds the same shapes.
- `ovlp_sq_gds.ctr`: GDSII direct-frontend sanity/XOR regression using `src/ovlp_sq.gds`.
- `ctr_oasis_gds.ctr`: minimal sample showing `decl design ... = file.gds|file.oas` and layer refs.

Example (the 2nd argument is `max_layers`; SDT_16.oas has 33 drawn layers, layers beyond the
limit are dropped with a `WARNING: ... layer(s) not loaded` line):
```sh
cd src && ./MAGPARSER.exe db/regressions/SDT_oasis.ctr 64
```

## Hierarchical GDSII/OASIS load (`hier_load/`)
- `run_hier_load_regression.sh [MAGPARSER.exe] [workdir]`: KLayout builds a hierarchical layout
  (`gen_hier_input.py`: all 8 orthogonal orientations, a mirrored regular array, a 3-level
  rotated/mirrored nest, abutting flipped rows, irregular OASIS repetitions) as `.oas` and `.gds`;
  MAGPARSER loads each with `decl design` and writes it with `exec oasout`; `hier_check.py` XORs the
  result with KLayout's flattening per layer. Guards the fix where `decl design` loaded only each
  cell's local shapes (SDT_16.oas lost the standard-cell met1 rails, 3% of the area).
```sh
bash src/db/regressions/hier_load/run_hier_load_regression.sh src/MAGPARSER.exe
```
Notes: external `/scratch1/...` paths and some in-repo layouts may need to be present (non-LFS) on the test machine; adjust `temp_folder`/paths as needed for x86-64+IFX runs.

## FASCL per-polygon properties -> OASIS (`fascl/`)
- `run_fascl_regression.sh [MAGPARSER.exe] [workdir]`: generates `fascl_in.gds` with KLayout
  (`gen_fascl_input.py`: rects, L/U shapes, rings, two holes, overlapping and corner-touching boxes,
  lattices and irregular placements), runs `fascl_props.ctr` (FASCL lambdas defining INT, FLOAT,
  STRING, STRUCT and WHEN-guarded properties; `propdump`; `oasout` with STRICT+CBLOCK+repetitions,
  64-byte CBLOCKs, no repetitions, plain; `.mag` output of a COPY to `*.oas`) and checks each OASIS
  file with `fascl_check.py`: geometry XOR, one shape per connected polygon, every property value
  recomputed from the input, CSV dumps, STRICT table offsets, CBLOCKs, repetition types and instance
  counts, PROPERTY-REPEAT; plus a lambda runtime type error. Exit 0 = pass. See `src/FASCL.md`.
```sh
bash src/db/regressions/fascl/run_fascl_regression.sh src/MAGPARSER.exe
```

## DEF cross-check (`db_defcheck`)
- `defcheck_mkALU.sh [--gds] [workdir]`: checks `64bit_ALU/gds/mkALU.oas` (and with `--gds`, `mkALU.gds`)
  against `def/mkALU.def`, and against the same DEF gzip'ed, using the SKY130 HD tech LEF and cell LEFs.
  Checks: DIEAREA, every COMPONENT against a top-cell placement, point probes for every wire/via/RECT/PIN,
  a per-layer XOR of the DEF geometry with the top cell (15 layers, 0 area), and every LEF PIN/OBS
  rectangle against the cell's geometry. It also runs a mutated `.def.gz` that must fail with each error
  located. Overrides: `MKALU_DIR`, `SKY130_HD`. Takes about 1 minute (1.5 minutes with `--gds`).
```sh
bash src/db/regressions/defcheck_mkALU.sh
src/db/db_defcheck --lef tech.tlef --lef cells.lef design.def.gz layout.oas   # one-off
```

## DEF -> OASIS (`db_def2oas`)
- `def2oas_mkALU.sh [--klayout-xor] [workdir]`:
  - Converts `data/def2oas_props.def`, a small DEF that holds every kind of name and property.
    KLayout must read all of them back (`def2oas_props_check.py`): instance names (property
    61), DEF_STATUS/ATTR/PROPERTY, DEF_NET/DEF_PIN on shapes, pin labels, net and pin info,
    ROW/TRACKS/PROPERTYDEFINITIONS, and the transforms of N/FS/FN/S placements.
  - Converts `mkALU.def.gz` with the cells from `mkALU.oas`. db_defcheck must PASS with 0 XOR
    on 15 layers, and KLayout must see all 301203 placements named and DEF_NET on every met1
    shape.
  - `--klayout-xor` (+7 min) also XORs the result against `mkALU.oas`. The only expected
    difference is 81/14, a P&R marker that is not in the DEF.
```sh
bash src/db/regressions/def2oas_mkALU.sh
```

## Power grid in a DEF (`db_defpdn`, `defpdn/`)

`bash defpdn/run_defpdn_regression.sh [MAGPARSER.exe] [workdir]` (KLayout from `KLAYOUT` or PATH).

- Against OpenROAD (needs its source tree, `OPENROAD_PDN_TEST`, default `~/OpenROAD/src/pdn/test`;
  skipped without): the grid for `sky130_gcd/floorplan.def` with the parameters of
  `core_grid_offset_strap.tcl` equals pdngen's `core_grid_offset_strap.defok` wire for wire and via
  for via (`specialnets_cmp.py`), the rest of the DEF is untouched, and the `--arrays` form read
  into a lake XORs to zero against the golden DEF read by KLayout's LEF/DEF reader.
- A floorplan made by the script, with an old li1 supply and a clock special net: old supply wires
  removed, the other net kept, one rail per row boundary with ground under the N rows, both forms
  round-trip through the lake, XOR to zero against each other and against KLayout's reading of the
  plain DEF, and a second run changes nothing.
- With MAGPARSER: `--flat` merged area of every layer equals KLayout's; in the default hierarchical
  execution (the vias are placed cells) the eight `cut NOT metal` results are empty.

## MPW_MERGE (shuttle assembly)
- `mpw_merge_check.rb`: KLayout batch script that compares one slot of an `MPW_MERGE`
  output with its original file. It walks the hierarchy cell by cell and compares
  shape counts, a per-layer local XOR, the texts, and instances with their transforms,
  arrays and properties. Exit status 0 means the two are equivalent.
```sh
src/db/MPW_MERGE --verify -o two.oas slot-001/.../caravel_00070f74.oas slot-002/.../caravel_0007bc4e.oas
klayout -b -r src/db/regressions/mpw_merge_check.rb -rd a=slot-001/.../caravel_00070f74.oas \
        -rd b=two.oas -rd ta=caravel_00070f74 -rd tb=S001_caravel_00070f74
```

## RELATIONS.md stress regressions and rotated ARRAY replicas (`src/regress/stress/`)
Acceptance gate for algorithmic changes: `src/regress/stress/accept.sh [quick|full|rot400|large|all]`.
- `trs/relations_stress.py gen|run|list`: binds the atoms of every `RELATIONS.md` identity (22,442:
  Boolean over 2-4 layers + 9E-DIM selectors) to design layers, emits self-checking CTR (memoised
  sub-terms, `var trs_rules none`, negative controls that must fail) and maps failures back to
  relation ids (`suite.json`, `results.json`).
- Exactness rules: 0/90k degrees exact `ASSERT_ZERO`; other angles depth-1 exact, chained forms
  `X ASSERT_THIN nothing k` (passes iff `X SHRINK k` is empty, k = snap depth in dbu); selector
  identities only on Manhattan box designs.
- `stress_suite.py` tiers: `quick` (SMALL_SDT 0 deg 4 layers, SDT16S at 15/30/90, arraydesign
  replicas), `full` (all relations), `rot400` (373 rotated MW/SDT16S designs, 1/20 shards),
  `large` (MW4x4 replicated 4x4 and 16x16 at 0/15/30 deg: extent/range gate today).
- `memwatch.py`: SIGSTOP/SIGCONT on MemAvailable, kill on job RSS cap (shared GB10).
- `cgal_gold/run_cgal_gold.sh [--xcheck N]`: exact CGAL (Epeck `Polygon_set_2`) golden over the
  212 any-angle gold clips: E = A op B exactly, our result C must satisfy C in E(+)S_1/2 and
  E(-)S_1/2 in C (exact Minkowski tube check, one snap rounding); exact areas cross-checked
  against the independent Fraction gold (`regress/anyangle/gold/gold_check.py`). Today: 0 of 212
  failures for the engine, KLayout's merged-then-Boolean flow leaves the 1/2 tube on 46.
- Memory: idle trapezoid layers go to a lossless zstd cold form (`trap_compact.f90`, ~10.8 B per
  trapezoid instead of 40) when the expanded working set exceeds `MAGPARSER_COMPACT_BUDGET_GB`.
- Profiling: `MAGPARSER_AA_PROFILE=1` prints the per-phase time of every any-angle Boolean.

CTR array replication (any angle):
```
decl arraydesign d = LIB.oas [CELL name] COLS c ROWS r [STEP sx sy] [GAP g] [ROT deg]
                     [ORIGIN x y] [MIRROR] [WRITE wrapper.oas] [DRYRUN]
```
Writes a wrapper OASIS (cell placed at integer offsets `round(R*(ORIGIN+i*STEP))`, explicit-point
repetition), checks the extent against int32 and (with `var anyangle 1`) the 2^30 trapezoid range,
then loads it like `decl hierdesign d = LIB.oas wrapper.oas`. MW4x4 16x16 at 15 deg: extent
(-59726138,-48258;186285272,272656037), identical to KLayout's bbox of the wrapper.

### Band-local snap rounding (plan D3, `src/regress/stress/bandinv/`)
Hobby snap rounding is global, so cutting a layout into bands would normally change the result.
With seam rows every G dbu (`MAGPARSER_TRAP_SEAM_GRID=G`), each edge's crossing with y = kG is
an extra hot pixel (rounded half up like ordinary crossings). That splits every chain at the
seams, so a band of whole G rows can be rounded on its own: `TrapSnapRound(..., seam, rlo, rhi)`
takes the edges meeting rows rlo-1..rhi+1 and keeps only the hot pixels and chain points inside
the band. `TrapBooleanBanded` (`MAGPARSER_TRAP_BAND_ROWS=m`, bands of m*G rows) sweeps each band,
then `TrapStitchSeams` joins trapezoids across the seams. The banded result is identical,
trapezoid for trapezoid, to the one-pass seam result for every m. This is the property the
out-of-core and cluster band executors rely on.
- `MAGPARSER_TRAP_BAND_CHECK=1` computes both and prints `BANDCHECK PASS|FAIL` for each op.
- `TRAPBOOL.exe` uses the same environment variables.
- `run_bandinv.sh [MAGPARSER.exe] [workdir]`: SDT16S at 15°/30°/45° with G = 1024..65536 and m = 1..50. It is in stress tier quick (`q_bandinv`).
- Seam results also pass the gold checks: all 212 clips with G=8, m=3 stay within the H <= 1/2 tube in both `gold_check.py` and CGAL.
- Without the variables, nothing changes: the classic one-pass rounding is used.

### Replicated-array census without flattening (`TRAPCENSUS.exe`, `src/regress/stress/census/`)
`repl_trap.f90` (`ReplTrapModule`) stores a `decl arraydesign` design without replicating it:
- the leaf cell's polygons, rotated once, with int32 vertices bucketed by seam rows;
- the integer instance offsets, from `ldb_array_offsets`.

`ReplExtract` rebuilds one band's polygons from the instances that meet it. `BandRunOne` then runs
`TrapBooleanBand`, which rounds and sweeps that one band. The ops are OR, AND, NOT, XOR, B NOT A, A
and B, snapped jointly. For each op the band produces:
- a trapezoid count;
- the exact twice-area (an integer, because every band corner is a seam pixel centre);
- a digest that is the same for any band plan (sum and xor of `trap_hash` over the trapezoids, cut at seam rows).

Each band also checks four area identities exactly. One jsonl line per band gives checkpoint and
resume, and `-bands b0:b1` runs a range of bands (for cluster splits). The census is the sum over
all bands.

```
TRAPCENSUS.exe LIB.oas CELL|- COLS ROWS GAP ROT LA/DA LB/DB [-G seam] [-m band_rows] [-o bands.jsonl]
               [-bands b0:b1] [-flat array.oas] [-memo] [-patterns] [-tmp dir] [-mirror] [-store FILE|mem]
```
- `-store FILE|mem`: materialises the global-seam census in a streaming deduplicated store per op
  (`src/TRAP_DEDUP.md` section 6) and re-verifies every band from the store (`STOREVERIFY PASS|FAIL`:
  count, exact twice-area and seam-cut digest against the band's census values). Not with `-memo`.
- `-flat`: also flattens the written array and checks that the one-pass seam result equals the census exactly (FLATCHECK).
- `-memo`: exact replication. It first checks that the instances are pairwise disjoint (a separating-axis test with a 4 dbu margin). It then runs the bands on the leaf only. Each result is multiplied by the instance count for counts and areas, and hashed once per translated copy for the digests. Seams are relative to each instance, so the result differs from a global-seam run by about 1e-8 relative area.
- `-patterns`: sweeps only AND, NOT and B NOT A, and derives the areas of OR, XOR, A and B from them (2.3x faster).

`run_census.sh` (stress tier full, `f_census_sdt2x2`) runs SMALL_SDT 2x2 at 15° and 30° and checks:
- FLATCHECK;
- band-plan invariance (m=3 against m=7, with the second run split and resumed);
- memo 1x1 equals banded 1x1;
- patterns equals full.

The global-seam banded census is expensive on this CPU: MW4x4 16x16 at 15°, layers 65/20 and
66/20, is about 3e11 flat trapezoids and needs about 120 s per 16K-row band, around 3 weeks in
total. That run is for the cluster or the GPU sweep. `-memo` makes the same design take hours on
one GB10.

Results for MW4x4 ARRAY 16x16 (GAP 20000), layers 65/20 x 66/20, G=65536, m=1, `-memo -patterns`
(`/scratch1/skoranne/STRESS_CENSUS/run_l4.sh`). `identities PASS` and 0 anomalies at both angles.
The swept trapezoid counts (AND + NOT + BNOTA) are 2.66e11 at each angle.

| angle | bands | run | peak RSS | AND n | NOT n | BNOTA n | OR 2A |
|---|---|---|---|---|---|---|---|
| 15° | 259 | 37 min | 11.8 GB | 51,925,637,888 | 80,139,243,008 | 133,594,358,272 | 48,863,627,557,903,872 |
| 30° | 281 | 57 min | 12.9 GB | 51,970,058,496 | 80,142,146,560 | 133,729,074,432 | 48,863,842,412,811,264 |

Sweep performance:
- **Multi-op sweep (`TrapSweepMulti`, default):**
  - One treap walk serves every operation of a Boolean call. Only the boundary flags and the open-trapezoid records are kept per operation.
  - `MAGPARSER_MULTI_SWEEP=0` gives the old one-sweep-per-operation path, with identical output.
- **Stitch:** stitching only considers raw trapezoids that touch an interior sweep band row. `MAGPARSER_STITCH_ALL=1` gives the reference path, with identical output.
- **Memo digest:** the memo digest (m pieces × 256 copies) runs as an OpenMP target kernel. `MAGPARSER_DIGEST_GPU=0` keeps it on the host.
- **Measured** on 13 heavy MW4x4 16x16 bands, 7 operations, memo mode: 315 s before, 129 s after. The sweep went from 9 s to 2–3 s per band.

## hierconnect/ — hierarchical CONNECT (polygons and nets over the cells)

`hierconnect/run_hierconnect_regression.sh [MAGPARSER.exe] [workdir]` (exit 0 = pass, about a
minute). Needs `make -C src/db db_hierconnect test_hier_connect`, a KLayout with Python (`KLAYOUT`)
and numpy/scipy. It runs `test_hier_connect` (also at two thread counts and with two mutations),
then six random hierarchical OASIS files from `mk_hiernet_case.py`: `db_hierconnect --verify` and
its counts against a pixel reference (`ref_nets.py` on the boxes KLayout flattens), and MAGPARSER
with `var connect hier|flat|check` (reference counts, identical `NET_ID` tables).
`HIERCONNECT_EXTRA="file.oas L:D L:D L:D"` adds a file of your own.

## hiertopo/ — hierarchical exact POLYGON / EDGE topological selectors

`hiertopo/run_hiertopo_regression.sh [n_dags] [seed]` (exit 0 = pass, about 2 minutes). Needs
`make -C src/db db_hierbool test_hier_topo` and a KLayout with Python. The script does three things:
- Runs `test_hier_topo`, which covers the pixel oracle, decomposition independence, D4 equivariance,
  and random hierarchical-vs-flat DAGs.
- Generates nested, deep, arrayed designs with `mk_hiertopo_case.py`, using seeds 7, 11 and 23.
  Their features: abutting arrays, all 8 orientations, parent-local geometry crossing instances,
  a shared cell placed at several levels, and an x2 magnification.
- Runs `db_hierbool --verify` for 25 operations, then checks the results against an independent
  KLayout reference (`kl_hiertopo_check.py`) with `min_coherence=True`, i.e. corner contact does
  not connect. The edge operations are compared as 1-unit strips on the interior side of A.
- Runs a three-way MAGPARSER CTR A/B (third argument: MAGPARSER.exe): flat `POLY_<op>` vs
  hierarchical `POLY_<op>` (`var hier_bool_run 1`) vs the db_hierbool result, using XOR and
  ASSERT_ZERO.
`test_hier_topo` also enumerates the placement space exhaustively (5.86M cases).
`HB_TOPO_NO_EXHAUSTIVE=1` skips that part.

All hierarchical operations run by minimal promotion (`src/db/hier_min.cpp`, HPLAN H10).
`make -C src/db test_hier_min && src/db/test_hier_min [n] [seed]` tests the engine itself:
Booleans vs flat, the promoted set against the Lean conflict set (brute force, 21 operator
families), variant sharing and determinism. Environment switches:
- `HB_HIER_LEGACY=1`: the earlier whole-occurrence engine for selectors / predicates / checks.
- `HIERBOOL_ENGINE=context`: the context-variant Boolean engine (also chosen by `--json`,
  `--shards`, `--preserve`, `--no-inline`).
- `HB_MIN_PROF=1`: per-cell plan timings on stderr. `HB_MIN_NO_INLINE=1`: keep once-referenced
  variant cells. `HB_MIN_CTX_CHUNK=n`: foreign boxes matched at a time (default 1M; the plan does
  not depend on it). `HIERBOOL_THREADS=n`. `HIERBOOL_FILE_CACHE=0`: reopen the input per operation.
- `HIERBOOL_KEEP_MB=n`: the largest loaded model MAGPARSER keeps for the hierarchical operations instead
  of parsing the file again (default: half of the memory available beside it, at least 1024); 0: never.
- `HIERBOOL_KERNEL_GAIN=x`: an operation called from MAGPARSER runs on the kept merged flat layers
  (`src/db/flat_kernel.cpp`) below x flat boxes per box the plan would handle (default 8 for Booleans,
  20 for selectors and checks; SIZE always; 0: never), from `HIERBOOL_KERNEL_MIN` (200,000) to
  `HIERBOOL_KERNEL_MAX` (150,000,000) flat boxes. `HIERBOOL_FLAT_CACHE_MB` (3072): memory for the
  kept layers. `HIERBOOL_PREFETCH=1`: also for small files, so that a regression run covers the
  operations on a stripped file; `HIERBOOL_PREFETCH=0`: split the file into layers at the first operation, not in the
  background after loading. `HIERBOOL_KERNEL_VERBOSE=1`: the route figures and the time of each step.
- `MAGPARSER_BOX_KERNEL_MIN=n`: the box by box selectors (INTERACT, CUT, INSIDE_EDGE, ...) use
  `src/db/box_select.cpp` from n boxes on (default 100,000; negative: never). Same boxes either way.
  `HIERBOOL_GRID_CACHE_MB` (512): memory for the grids kept between them.
- `HIERBOOL_FLAT_GAIN=x`: what the kernel does not take: a Boolean called from MAGPARSER runs flat below x flat boxes per box the plan
  would handle (default 3; 0: never), from 500,000 flat boxes on.
- `HIERBOOL_FLAT_PASS=n`: the largest flat operand size (boxes, default 48,000,000; 0 or
  `HIERBOOL_FORCE`: never) for which a selector, predicate or check called from MAGPARSER is
  evaluated in one flat pass (`src/db/hier_flat.cpp`) instead of by a plan; also only when the
  flat size is below ten times what the plan would visit. `HIERBOOL_DAG_CACHE_MB` (1024),
  `HIERBOOL_PLAN_CACHE_MB` (2048, once for plans and once for flat layers): memory for what is kept
  between operations; 0 keeps nothing.
- `make -C src/db test_hier_flat && src/db/test_hier_flat [seed]`: the tiled and parallel kernels
  against their sequential forms, and the flat pass and kept plans against fresh plans.
- `make -C src/db test_stream_codecs && src/db/test_stream_codecs [seed] [files]`: `ldb_stream_shapes` against
  `ldb_iterate_polygons_flat` on random files, and the coders of the any-angle disk blocks, damaged bytes
  included. `fuzz/run_fuzz.sh` runs it under ASan and UBSan.
- `make -C src/db test_flat_plan && src/db/test_flat_plan [seed]`: the loader's flatten plan
  (`src/db/layoutdb_flatplan.cpp`) against the box iterator, box by box, on random files.
- Mutations (tests must fail): `HB_TOPO_MUTATE=1|2|4` drop the A conflicts, the B conflicts, one
  level of the B view; `HB_DIM_MUTATE=1|2` SPACE halo dmax-1 / none.

The proofs are in `lean/HierBoolean/MinimalHier.lean` and `MinimalDim.lean` (views, cover,
induction over variants, least promotion), on top of `PolyTopo.lean` (selectors, equivariance).
`PolyEngine.lean` models the earlier engine.

`hiertopo/run_hierdim_regression.sh [n_dags] [seed] [MAGPARSER.exe]` (exit 0 = pass, a few
minutes): hierarchical DIMENSIONAL checks (WIDTH / SPACE / ENCLOSURE, 5 thresholds in one pass)
and polygon / edge predicates (AREA, PERIMETER, BBOX_MIN/MAX, RECT, EDGE_LENGTH, NOT_*).  Needs
`make -C src/db db_hierbool test_hier_dim` and a KLayout with Python.
- `test_hier_dim` (pixel oracle, multi-threshold == single threshold, D4 equivariance, random and
  exhaustive hierarchical-vs-flat) plus a halo mutation that must be caught.
- metal/via designs from `mk_hierdim_case.py` (seeds 5, 11, 23): `db_hierbool --verify`, then
  `kl_hierdim_check.py` (KLayout `width_check` / `space_check` / `enclosing_check`, projection
  metric) and `kl_hierpred_check.py`, XOR 0.
- MAGPARSER three-way CTR A/B: flat `DIM_*` / `POLY_<pred>` vs `var hier_bool_run 1` vs db_hierbool.
Proofs: `lean/HierBoolean/MinimalDim.lean` (WIDTH / ENCLOSURE per polygon without halo, SPACE
from views), `lean/HierBoolean/DimCheck.lean`, `lean/HierBoolean/PolyPred.lean`.
