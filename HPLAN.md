# HPLAN: Hierarchical Boolean Execution + Feature/Perf Gap Closure

## 0. Scope / anchors (verified)
- Feature gap baseline: `KLAYOUT_OPERATIONS.md` (KLayout DRC Reference inventory vs CTR dispatch in `src/controlparser.f90`). Main gaps: alias/merge exposure, transforms (`MOVE/SCALE/ROTATE/MIRROR/TRANSFORM`), per-object `EXTENTS`, area/perimeter filters, DRC edge-pair checks (`WIDTH/SPACE/ENCLOSING/OVERLAP/NOTCH`), typed edge/text/property/net model.
- Existing MAGPARSER boolean/topo surface: CTR single-char `+ * @ ~ ! ^` and text ops `OR2/AND2/XOR/NOT/FRAMENOT/INTERACT/.../SIZE/GROW/SHRINK/OVERUNDER/UNDEROVER/EXTENT/COPY/GRID` (`src/controlparser.f90`). `BandedRun`/`TilePlan` exists (`src/band_exec.f90`).
- Hierarchy today: `decl hierdesign` + `LoadLayoutDBFileHier` flattens GDSII/OASIS into layers (`src/layoutdb_loader.f90` uses C++ layer-major flatten plan `ldb_flat_plan_*`); `exec hierextent/hierinfo` exist; viewer has cell view / `--flatten`. No hierarchical boolean execution.
- Cluster today: `cluster/mp` (`mpcoord.jl`, `CtrFront.jl`, `CompactWire.jl`, MAGPARSER `--rpc-serve`) runs CTR DAG ops over Distributed.jl + loopback RPC; supports tile splitting (`cluster_tile_boxes`/`cluster_tiles`, `TILE_*`) and CLW1 transport. Needs thorough correctness/perf testing on real multi-host + large OASIS.
- Large local data (examples): `/scratch1/skoranne/LARGE_DESIGNS/MW_8x8/MW_8x8_{1L,5L,10L}.oas` (~2.2G/3.0G/3.8G), `/scratch1/skoranne/LARGE_DESIGNS/NV_NVDLA_top_out/NV_NVDLA_top.oas` (~5.9M), PNR OASIS under `/scratch1/skoranne/PNR_EXPERIMENT/`.

## 1. Problem statement (concrete)
Given a hierarchical layout with layer set `L = {l1..lN}` and cell DAG `C = (V,E,r)` (`|V|=M`, root `r`, edges = placements with transform `t in T`), define:

- `Flat(r, l) in P(Z^2)` : flattened polygon/box set of layer `l` at root.
- `Hier(r)` : original DAG.
- `Lift(Hier(r)) = H'` : DAG over cells `V x L` where each lifted cell `(c,l)` contains only geometry of layer `l` of `c`, and placements carry `(t, l)`; `Lift` is semantics-preserving: `Flat(H',l) = Flat(Hier(r),l)`.

For boolean op `op in {AND, OR, NOT, XOR}` and layers `a,b -> out`:
- **Correctness goal**: `Flat(ExecHier(op, H', a,b,out)) == Flat(op, Flat(r,a), Flat(r,b))` (region equality; XOR-empty / digest-equal under canonicalization).
- **Minimal computation goal**: evaluate `op` once per *equivalence class* of placement-induced local configurations, not once per placed instance.
- **Minimal output goal**: emit result as hierarchical DAG/cell instances wherever region-equivalent to flat output (`XOR == empty`); allow cell sharing/repetition; do not materialize flat where hierarchical emission is equivalent.

Non-goal (initially): edge-pair DRC rules; only region booleans.

## 2. Mathematical model (proof obligations)

### 2.1 Objects
- Region algebra `R`: closed under union/intersection/difference/symmetric difference; equivalence `A ~ B <-> area(A XOR B)=0`.
- Transform group/action: `T` is the placement transform set (at minimum translations; extend to orthogonal/magnified OASIS transforms as represented). Action `t . A` distributes over booleans: `t.(A op B) = (t.A) op (t.B)`.
- Layout semantics: `S(c,l) = G(c,l) ∪ ⋃_{(c -> d, t_i) in E(c)} t_i . S(d,l)` (least fixed point over DAG).

### 2.2 Core lemmas (Lean targets)
1. **Flatten distributivity**: `Flat` commutes with lift/projection by layer.
2. **Boolean naturality**: for `op in {∧,∨,\\,⊕}`, `S(c,a op b) ~ G(c,a) op G(c,b) ∪ ⋃ t_i . S(d,a op b)` when local/interaction terms handled (see 2.3).
3. **Local sufficiency (cell-local case)**: if placement interactions do not cross cell boundary effects for operand pair, `ExecHier` on cell template + placement replication equals flat op.
4. **Interaction completeness**: any flat boolean result difference arises only from (a) same-cell local geometry, (b) cross-placement overlap/abutment within a parent context, or (c) parent-over-child interactions; partition covers all cases.
5. **Induction**: structural induction over DAG (leaves first) proves whole-root equivalence given 1-4.

Lean workspace: `lean/` (Lake). Add `lean/HierBoolean/` modules; keep proofs aligned with executable model in Julia reference (`trs/`-style: reference spec first, then Fortran implementation).

### 2.3 Interaction model (why "easy" booleans still need care)
- AND/XOR can create geometry only where operands overlap; OR/NOT can propagate through parent context.
- Placement interaction classes per parent:
  - `I0`: disjoint placements, no parent geometry interaction => reusable cell result.
  - `I1`: placement interacts with parent geometry only => evaluate template vs parent once per unique (template, transform, parent-overlap).
  - `I2`: placements interact with each other => evaluate pair/group in parent context; use symmetry equivalence classes.
- A cell result is reusable only for identical `(shape, transform-class, context-halo)` signatures.

## 3. Hierarchical boolean execution plan

Status 2026-12-14 (branch `review/hier-boolean-dec14`). Engine: `src/db/hier_engine.{hpp,cpp}`;
entry points `ldb_hierbool_ex` (C API), `db_hierbool` (CLI), MAGPARSER `var hier_bool_run 1`.
Proofs: `lean/HierBoolean/Context.lean` (no `sorry`). Tests: `src/db/test_hier_engine`,
`src/db/regressions/hierbool/run_hierbool_regression.sh` (KLayout ground truth).

### Stage H0 - Spec + instrumentation (no behavior change)
- [x] Executable spec: `test_hier_engine` checks `area(flat_op XOR flatten(hier)) == 0` for every op;
      `db_hierbool --verify` does the same per root on real files (rc 4 on mismatch).
- [x] DAG report: `db_hierbool --report` / `dag_report()` prints `HIERDAG` lines (cells, roots, placements,
      arrays, array elements, magnified, depth, transform classes, per-cell local box counts).
- [x] Baseline metrics (MW4x4_HIER.oas: 970,599 placements, 16.4M flat instances; GB10, 20 threads):
      | op (A, B) | variants | eval | total | peak RSS | output |
      |---|---|---|---|---|---|
      | AND poly 66/20, diff 65/20 | 263 | ~1 s | 3.8-5.6 s | 1.6-1.8 GB | 4,273 boxes + 699K inst (67M flat-equivalent) |
      | AND met1 68/20, li1 67/20 | 3,515 | 13.6 s | ~47 s | 3.5 GB | 13.0M boxes, J 15.19M |
      | OR  met1, li1 | 266 | - | 12.8 s | - | - |
      | XOR met1, li1 | 473K | - | 88 s | - | - |
      FFT16Complex16.oas: 12/12 op x layer-pair cases KLayout XOR-clean.
- [x] Benchmark harness: `src/db/regressions/hierbool/bench_hierbool.py` appends one JSON line per case
      (rev, branch, compiler, host, threads, wall time, per-case peak RSS, variants/patches/output/J);
      per-case time/RSS budgets, exit status = failed cases. 2026-12-14 (GB10, hierbool-review-fixes):
      poly AND 5-14 s / 1.57 GB, met1-li1 AND 35 s / 3.30 GB, OR 17 s / 2.63 GB, poly NOT 5.5 s / 1.56 GB.

### Stage H1 - Lifted DAG representation (`M*N` single-layer cells)
- [x] Lifted model `hb::Dag` (cell -> A/B boxes + placements with exact transforms in
      G = (D4 x Z>0) |x Z^2 and array lattices); (cell, layer) nodes with an empty flat subtree are pruned.
- [x] Built from the OASIS/GDS reader without flattening (`build_dag` in `hierbool_lib.cpp`);
      magnified placements inlined; non-orthogonal placements carrying operand geometry rejected (rc 3).
- [~] MAGPARSER keeps the flat path; the hierarchical path is an OASIS round trip
      (`var hier_bool_run 1`: input file -> engine -> temp OASIS in `temp_folder` -> flattened read).
      No `decl hierdb`. One helper `HierHookTry` (controlparser) serves `+ * @ ~ ! ^` and the text
      Booleans OR2/OR/JOIN/PLUS/|/AND2/NOT/MINUS/SUBTRACT/XOR (topological selectors stay flat: they are
      box-level in MAGPARSER). Eligible only when both operands come from the same `.oas`, are named
      `L<n>_D<m>`, hold no any-angle traps and were not written by an earlier `exec run` (dirty set);
      otherwise, or on any engine error, the flat operation runs.
- [x] Accuracy guards in `build_dag` (rc 3 -> flat fallback): operand layers whose box view is an
      approximation (any-angle polygons/paths, round ends; `LdbFile::approx_layers` recorded by the
      OASIS and GDSII readers), placements of cells not in the file (unloaded libraries).
- [x] Lift/flatten equivalence is covered by the per-root verify (flatten_dag vs flatten_result).

### Stage H2 - Hierarchical booleans (AND/OR/NOT/XOR)
- [x] Post-order evaluation with *contexts*: foreign geometry pulled back into child coordinates,
      clipped to the child's own flat footprint, hashed; one variant per (cell, context).
      Responsibility (Lean `cover_decomp`, `resp_A`, `owners_A_correct`): NOT -> A-owners,
      AND -> A or B owners (auto: layer with more non-leaf geometry), XOR -> both, OR -> no context.
- [x] Exact for overlaps of any kind (parent/child, siblings, overlapping array pitch); no flatten fallback.
- [x] Output hierarchy emitted (cells `name` / `name$H<n>`); `flatten_result` for comparison.
- [x] Correctness: random DAGs (8 orientations, mag 2, separable/transposed/skewed/negative lattices),
      >60K op-cases; KLayout XOR-clean on synthetic (2 roots, 8 cases) and FFT16 (12 cases).

### Stage H3 - Symmetry-group search
- [x] Signature = (cell, canonical context hash); placement transforms act exactly (integer D4 matrices).
- [x] Array lattice orbits: elements not hit by external geometry are classed by the neighbour
      presence mask (Lean `orbit_ctx`): a W x H array costs O(#classes) evaluations.
- [x] Cost J = w_cpu*box_ops + w_cells*cells + w_inst*instances + w_boxes*boxes (`Options`, reported).
- [x] Decision with a cost term: AND patch vs specialise per once-used context (Lean `and_patch`);
      met1/li1 AND variants 514K -> 3,515, eval 106 s -> 13.6 s, J 15.34M -> 15.19M.
- [ ] Beam search over {flatten-subtree, dilate-halo, merge-siblings}: not implemented (greedy only).
- [x] Plan recorded: `--json plan.json` (input/eval/output/cost/timers + specialised cells).

### Stage H4 - Minimal-output emission
- [x] Emit candidates: unchanged child ref (empty-context variant), specialised cell, parent-local
      patch boxes, inlined once-used variant (unless PRESERVE), whole array or row-runs merged across rows.
- [~] Lowest-cost choice is local (patch vs specialise, inline singletons); no global optimum claimed.
- [x] Verifier: `--verify` / `verify=1` (flat-vs-hier XOR per root, budgeted).
- [x] Metrics: out cells/instances/boxes, flat-equivalent boxes, reuse factor, inlined count.

### Stage H5 - Cluster integration (scale-out)
- [ ] Executing the plan on `cluster/mp` (tasks per shard): not done.
- [x] Deterministic partitioning by cell/signature: `shard_plan()` / `db_hierbool --shards N
      --shard-json f` (LPT with child-locality affinity, 10% capacity slack, tie-break on cell name and
      context key; reports imbalance and cross-shard dependency edges). FFT16 AND, 4 shards:
      447 tasks, imbalance 1.0004, 116/218 cross-shard edges. Tested for determinism in `test_hier_engine`.
- [ ] Fault tolerance / multi-node throughput tests.

### Stage H6 - Performance hardening
- [x] Never flattens the design: contexts gathered per element from a thread-safe grid index;
      own-footprint clip bounded by `own_flat_limit` (the gather stops as soon as the limit is passed);
      `hier_bool`/`dag_report` no longer copy the DAG to find roots (MW4x4 poly AND peak RSS 1.80 -> 1.61 GB).
- [x] Parallel: plan -> parallel contexts -> deterministic resolve -> parallel leaf evaluation;
      large cells evaluated in parallel tiles (`tile_boxes`). Output identical across thread counts.
- [ ] Reuse MAGPARSER banded/GPU kernels inside cell-local evaluation (CPU scanline only today).
- [~] Large OASIS tier with RSS/time budgets: `bench_hierbool.py` (default MW4x4_HIER set or `--cases`).
      Flat vs hier vs cluster comparison matrix: not done.
      Remaining hot spots: OASIS read/write and local evaluation of the largest cells.

### Stage H7 - Exact POLYGON / EDGE topological selectors, hierarchical (done)
Polygon = 4-connected component of the point set (PNUM), never a box.  Edge = unit boundary edge
of A, classified by B on its two sides.
- [x] `src/db/hier_topo.{hpp,cpp}`:
  - `topo_flat`: exact flat selectors. Polygon ops: INTERACT, INSIDE, OUTSIDE, TOUCH, CUT, MEET,
    EQUAL, CONTAINS, OVERLAPS, COVERS, COVEREDBY, DISJOINT, each with NOT_*. Edge ops: INSIDE_EDGE,
    OUTSIDE_EDGE, COINCIDENT_INSIDE_EDGE, COINCIDENT_OUTSIDE_EDGE, each with NOT_*.
  - `hier_topo`: the NxM cells x layers DAG with induction over cells.
    - An occurrence is I0 (clean) if all three hold: its A has no segment contact with foreign A
      (c1), its A has no contact with foreign B (c2), and its B has no contact with foreign A (c3).
      A clean occurrence becomes a reference to R(cell), placed by a D4 x Z^2 transform.
    - I1 (touches the parent's local geometry) and I2 (touches a sibling) occurrences are
      descended into with their context. Magnified placements are always descended into.
  - Routed from `ldb_hierop_file`, `ldb_hiertopo_ex` and `db_hierbool` (`--verify`: flattened
    hierarchical result == flat exact result). The old box-level legacy path is no longer used
    for these ops. `ldb_poly_topo_flat` is the flat C entry point.
- [x] Lean (`lean/HierBoolean/PolyTopo.lean`, no sorry; axioms propext / Quot.sound /
  Classical.choice only):
  - `sel_repr`: results are independent of the box decomposition.
  - `pnum_part`, `facts_part`, `sel_decomp`/`esel_decomp`, `sel_list`/`esel_list`: locality of
    separated parts.
  - `pnum_image`, `facts_image`, `sel_image`/`esel_image`, `rotI`/`mirI`/`trI`/`d4z2`:
    equivariance under D4 x Z^2.
  - `hier_correct`/`hier_correct_edges`: induction over the DAG gives hierarchical = flat.
  - `box_conn`, `box_eadj_iff`, `boxes_pnum`: box union-find = pixel 4-components.
  - `clean_test_sound`: the clipped closed-bbox I0 test establishes the Sep conditions.
  - `inside_one_comp`: COVEREDBY = INSIDE and COVERS = CONTAINS at polygon level.
- [x] Tests:
  - `test_hier_topo`: flat vs pixel oracle, redecomposition, D4 equivariance (38,400 checks); and
    hierarchical vs flat on random deep/arrayed/abutting/magnified DAGs (2,266 cases, 47.7M I0
    refs, 21.6M I1/I2).
  - Mutation `HB_TOPO_MUTATE=1|2|4` (drops c1/c2/c3): every mutation is caught.
  - `regressions/hiertopo/run_hiertopo_regression.sh`: 3 KLayout-generated nested/deep/arrayed
    designs x 25 ops, flat-vs-hier verify plus an independent KLayout reference (XOR 0, equal
    polygon counts).
- [x] Engine link (`lean/HierBoolean/PolyEngine.lean`, no sorry):
  - `Run` models C++ `expand` step by step: dirty items (I1/I2, magnified) push their
    placements and add local boxes to the residual; clean items need a D4 x Z^2 `GIso`.
    `run_cover` proves `cover`.
  - `I0Test` is the C++ clipped closed-bbox test (c1/c2/c3), with `gather_complete` and
    `bbox_image`. `test_sep` and `pairwise_of_tests` prove `sep`.
  - `engine_correct` / `engine_correct_edges`: the engine result equals the flat selection for
    every cell.
  - Also: the D4 group laws (`d4_laws`), array elements as lattice orbits (`array_elem`), and the
    PNUM independence of Booleans (`bool_repr`, `bool_image`).
  - Still trusted, and covered by tests rather than the proof: `topo_flat` == `Sel` (pixel
    oracle), the completeness of gather(), and the bbox() hulls.
- [x] Pruning arithmetic (`lean/HierBoolean/Prune.lean`):
  - `fdiv_spec` / `cdiv_spec`: floor and ceiling division are correct.
  - `range1_correct`: an array index is in range iff its element's interval meets the window.
  - `elems_complete`: no array element that meets the window is skipped.
  - `array_corners`: bbox() hulls only the corner elements, and that hull contains every element.
  - `covl_iso`: the inv_window test is invariant under D4 x Z^2.
  - C++ transcription checks:
    - `range1_selfcheck`: brute force over all small arguments, 0 violations.
    - `bbox_selfcheck`: enumerates every array element. It runs on every test DAG and at run
      time in `ldb_hiertopo_ex`, which refuses the result if any hull is wrong.
- [x] Exhaustive placement-space test (`test_hier_topo` part 5):
  - Space: 6x6 child-pattern pairs x all 8 orientations x every offset in [-6,6]^2 x 3 parent-local
    variants, at 1 and 2 levels (arrayed parent, overlapping to separated pitch).
  - Result: 5.86M op cases, hierarchical == flat.
  - Each mutation `HB_TOPO_MUTATE=1|2|4` gives 220k-400k failures.
- [x] MAGPARSER exact selectors: `POLY_<op>` / `POLY [NOT] <op> [EDGE]` (`PolyTopoFlat` through
  `ldb_poly_topo_flat`). With `var hier_bool_run 1` they go through `HierHookTry` to the
  hierarchical engine. The hiertopo regression runs a three-way CTR A/B per op and seed: flat vs
  hierarchical vs the db_hierbool/KLayout-checked result, all 25/25 with 0 ASSERT_ZERO failures.
  The old keyword selectors (`INTERACT`, ...) stay box-level for compatibility.

### Stage H8 - Hierarchical DIMENSIONAL checks, polygon and edge predicates (done)
Pixel model, projection metric with exact shielding.  A dimensional marker is a straight run of
pixels along a row or a column: WIDTH (a run of A between two non-A pixels), SPACE (a run of non-A
between two A pixels, notches included) and ENCLOSURE (a run of O minus I from an I-and-O pixel to a
non-O pixel; length 0 = inner edge on the outer edge, reported as a boundary edge).
- [x] `src/db/hier_topo.{hpp,cpp}`:
  - `dim_flat`: elementary y-band sweep per orientation (columns by transposition).  Runs are found
    once at dmax = max(ds) with their length and filtered per threshold, so WIDTH < 0.5 and
    WIDTH < 0.6 (any number of thresholds) are ONE pass.  `dim_pixel_oracle` is the definition.
  - `hier_dim`: a dimensional mode of the topo engine.  An occurrence is clean when no foreign box
    of a layer the check reads (A; A and B for ENCLOSURE) meets the closed hull of its geometry
    expanded by halo = dmax.  One plan at dmax serves every threshold.  `dim_xf` swaps H and V runs
    under 90/270 degree placements.  `flatten_dim` for verification.
  - Polygon predicates AREA, PERIMETER, BBOX_MIN, BBOX_MAX, RECT (and NOT_*), selecting values in
    [lo, hi); edge predicate EDGE_LENGTH on maximal boundary edges.  They read A only, so only
    condition c1 decides cleanliness.
  - C API: `ldb_hierdim_ex` (all thresholds -> out datatype + k; ENCLOSURE zero-length markers ->
    datatype + 100 + k), `ldb_dim_flat`, `ldb_poly_pred_flat`, `ldb_hierop_file2`;
    `db_hierbool WIDTH|SPACE|ENCLOSURE --thresholds d1,d2,..` and `AREA|... --range lo,hi`, all with
    `--verify` (hierarchical == flat, and every threshold == its single-threshold run).
- [x] Lean, no sorry (axioms propext / Quot.sound / Classical.choice only):
  - `lean/HierBoolean/DimCheck.lean`: `V_threshold` (thresholds by filtering), `V_decomp` /
    `V_list` (locality of parts separated at dmax), `V_image` with `DIso` (`rotD`, `mirD`, `trD`,
    `d4z2D`), `dim_hier_correct` (induction over the cell DAG in placement coordinate space),
    `dim_hier_thresholds` (one plan at dmax answers every d <= dmax), `halo_sep` / `halo_sepD`
    (the C++ closed-hull halo test gives distance >= h + 2, so any halo >= dmax - 1 suffices).
  - `lean/HierBoolean/PolyPred.lean`: `psel_decomp` / `psel_list` / `psel_image` /
    `pred_hier_correct` (any placement-invariant polygon predicate, c1 only); `rect_rotI`,
    `rect_mirI`, `rect_trI`, `inv_comp` (RECT is D4 x Z^2-invariant); maximal edges `ERun`,
    `erun_part`, `esel_run_decomp`, `erun_image` / `DirIso`, `epred_hier_correct`.
- [x] Tests (`test_hier_dim`):
  - flat vs pixel oracle, re-decomposition, D4 x Z^2 equivariance, multi-threshold == single
    threshold: 43,200 checks; predicates: 28,800 checks.
  - hierarchical vs flat on random deep/arrayed/abutting/magnified DAGs, 6 thresholds per plan
    (1,431 op x root cases, 144k clean refs, 7.3M dirty); predicates 5,724 cases.
  - exhaustive placement space: 4x4 patterns x 8 orientations x offsets [-9,9]^2 x 2 levels,
    173,568 op cases.  Mutation `HB_DIM_MUTATE=1` (halo dmax-2) and `=2` (halo 0) are caught;
    `HB_TOPO_MUTATE=1` (drop c1) is caught for the predicates.
  - `regressions/hiertopo/run_hierdim_regression.sh`: 3 KLayout-generated metal/via designs x
    (3 checks x 5 thresholds + 12 predicates), db_hierbool --verify, independent KLayout reference
    (`kl_hierdim_check.py`: `width_check` / `space_check` / `enclosing_check` with projection
    metric; `kl_hierpred_check.py`: `with_area`, `with_perimeter`, `with_bbox_min/max`,
    `rectangles`, polygon edges), XOR 0; MAGPARSER CTR three-way A/B 8/8.
- [x] MAGPARSER: `DIM_WIDTH a nothing d`, `DIM_SPACE a nothing d`, `DIM_ENCLOSURE outer inner d`,
  `POLY_AREA|PERIMETER|BBOX_MIN|BBOX_MAX|EDGE_LENGTH a nothing lo [hi]` (and `POLY_NOT_*`),
  `POLY_RECT a nothing`; values in user units.  With `var hier_bool_run 1` they run hierarchically.
- Note: KLayout keeps a partially shielded edge pair whole; a run is per row / column.  The
  KLayout reference reduces each pair to the rows / columns whose straight gap lies in the
  marker's domain, after which the two agree exactly.

### Stage H9 - Hierarchical execution on by default (done)
- [x] MAGPARSER runs every eligible Boolean, `POLY_*` selector / predicate and `DIM_*` check
  hierarchically by default (`hier_bool_run = 1`).  An ineligible operation falls back to flat:
  operands not from the same `.oas`, rewritten since load, any-angle, an engine error, or
  (2026-12-21) operands drawn mostly in the top cell: the roots hold >= 4,000,000 boxes of the two
  layers and >= half of their flat total (`HIERBOOL_ROOT_FLAT`, `HIERBOOL_FORCE`), or the top's own
  boxes of the owner layer lie over >= half of the other layer's boxes below (straps over via
  pads).  Both are decided from statistics taken at load (`ldb_note_hier_stats`), before the
  hierarchical engine opens the file.
- [x] Flat is opt-in: CTR `var execution flat|hierarchical` (alias `var hier_bool_run 0|1`; it may
  change mid-file); CLI `MAGPARSER.exe f.ctr N --flat|--hier`; env `MAGPARSER_EXECUTION=flat`.
  Precedence: CTR > CLI > env > default.
- [x] Gate:
  - `regress.py --tier quick`: 32 PASS, 0 FAIL, and `compare` finds no differing case against the flat
    baseline.  None of those cases is eligible for the hierarchical path: their inputs are not
    `L<n>_D<m>` OASIS layers.  So this tier checks that the default changes nothing when the hook
    falls back; it does not exercise the hierarchical engine.
  - The hierbool, hiertopo and hierdim regressions pass; their flat reference sections now say
    `var execution flat` explicitly.
- [x] Docs: `docs/hierarchical/ch_hierarchical.tex` (+ standalone, README).

### Stage H10 - Minimal promotion: every family, large designs (done 2026-12-21)
Branch `feat/hier-minimal-promotion`. Engine `src/db/hier_min.cpp`; proofs
`lean/HierBoolean/MinimalHier.lean`, `MinimalDim.lean` (no `sorry`; axioms propext / Quot.sound /
Classical.choice).

Why: the H7/H8 engine classified whole occurrences. One abutting rail made a standard cell I2, and
then all of its geometry was evaluated in the parent, once per placement, with a linear scan of
the parent's boxes and placements per element. On a placed and routed design the top residual was
the flat design: every selector, predicate and dimensional check timed out (150 s) on MW4x4_HIER,
on any layer pair. The Boolean engine made one variant per distinct context geometry (473K for XOR).

- [x] Atom = polygon of A (Booleans: box of the owner layer). A polygon of an occurrence is
  promoted to the parent exactly when it is in conflict with foreign geometry; everything else
  is held by its cell and evaluated there once, against a view gathered read-only from the
  cell's own subtree. Conflicts:
  | operation | foreign A | foreign B |
  |---|---|---|
  | INTERACT INSIDE CUT COVEREDBY | edge contact | area overlap |
  | TOUCH EQUAL CONTAINS COVERS OVERLAPS, edge selectors | edge contact | edge contact |
  | OUTSIDE DISJOINT MEET | edge contact | corner contact |
  | AREA PERIMETER BBOX RECT EDGE_LENGTH, WIDTH | edge contact | none |
  | ENCLOSURE | edge contact | area overlap |
  | SPACE | straight gap < dmax | none |
  | AND, NOT (per box) | none | area overlap |
  | OR | none | none |
  A foreign B conflict counts only where the cell's own B does not already cover it (`effB`).
  WIDTH and ENCLOSURE need no halo (their markers lie inside one polygon); condition c3 is gone
  (B is read through a view, not partitioned).
- [x] Variant = (cell, removed polygons, child overrides): a function of the promoted SET, not of
  the foreign geometry. Hash-consed. Every polygon is evaluated once per cell, never per
  placement or per variant (`eval_polys`).
- [x] Output: one cell per live variant; a cell with several is a shared core (polygons no variant
  promotes, placements no variant overrides) plus a small cell per variant (`name$C`, `name$T<n>`,
  Booleans' second pass `$B`); once-referenced variant / core cells are spliced into the parent;
  arrays are kept as arrays (row runs merged across rows).
- [x] Cost: each placement element is classified once per cell (not per flat instance) through
  per-cell static R-trees (`RT`, thread-safe, logarithmic for long wires); classification and
  evaluation in parallel, variant numbering sequential (output independent of the thread count).
- [x] Booleans by the same engine (`hier_bool_min`, default in `ldb_hierbool_ex`): AND / NOT one
  pass, XOR two NOT passes with the roles exchanged, OR two passes without conflicts. The
  context-variant engine stays for PRESERVE_HIERARCHY, `--json`, `--shards`, or
  `HIERBOOL_ENGINE=context`.
- [x] Lean:
  - `facts_view`, `sel_view`, `esel_view`, `sel_window`: facts depend on B only next to the
    polygon, at `lvl f` (`lvl_table` = the C++ table).
  - `sel_cover`, `esel_cover`, `min_correct`, `min_correct_edges`: cover by held parts with their
    own views; induction over the DAG of variants.
  - Minimality: `root_poly_iff`, `view_iff`, `held_iff` (holdable iff no effective conflict),
    `held_exact`, `least_promotion` (a promotion set is sound iff it contains the conflict set),
    `keep_unsound` (EQUAL observes an A conflict), `contact_trichotomy` (a contact always forces a
    promotion, or the two polygons are duplicates), `tests_sound`.
  - Variants: `contact_union`, `touchB_union` (conflicts additive: delta against the cell),
    `contact_comp`.
  - Booleans: `bool_cover`, `xor_two_pass`, `bool_conflict_necessary` (pointwise necessity),
    `bool_held_exact`.
  - `MinimalDim.lean`: `width_part` / `width_cover`, `encl_part` / `encl_cover` (no halo),
    `V_view`, `space_owner` (SPACE from views), `dim_min_correct_width`, `dim_min_correct_encl`,
    `gap_iff`.
  - Scope: for a B conflict of a selector the proven claim is "least promotion that keeps every
    view context free"; a particular selector can give the same answer on a changed view. Still
    trusted and covered by tests: the flat kernels, the completeness of `gather`, the hulls, and
    that the code establishes the hypotheses of `min_correct` (cover / nocontact / view).
- [x] Tests:
  - `test_hier_min`: Booleans vs flat on random DAGs (18,000 cases); MINIMALITY ORACLE: the
    promoted set equals the Lean conflict set computed by brute force, 21 operator families x
    3,000 designs = 63,000 cases; sharing (a row of abutting cells keeps ONE variant and 51
    polygon evaluations whether it is 20 or 200 wide); shadowed B promotes nothing; determinism;
    the same plan when the foreign geometry is matched one box at a time (`HB_MIN_CTX_CHUNK=1`).
    Mutations `HB_TOPO_MUTATE=1|2` fail it.
  - `test_hier_topo` / `test_hier_dim` run this engine: random DAGs, exhaustive placement space
    (5,861,376 and 173,568 cases), all PASS; mutations `HB_TOPO_MUTATE=1|2|4` (A conflicts, B
    conflicts, one level of the B view) and `HB_DIM_MUTATE=1|2` (SPACE halo dmax-1 / none) caught.
  - Real designs, `db_hierbool --verify` (hierarchical == flat exact): FFT16Complex16.oas and
    cmac_int8_tile_top.gds, 5 layer pairs x 24 selectors / predicates / checks = 240 OK; Booleans
    5 pairs x 4 ops x 2 designs = 40 OK.
  - KLayout regressions (`run_hiertopo_regression.sh`, `run_hierdim_regression.sh`,
    `run_hierbool_regression.sh`, now with both Boolean engines) and the MAGPARSER CTR three-way
    A/B: PASS.
- [x] Results (GB10, 20 threads, host shared at load ~35; engine s / wall s / peak RSS):
  | design, operation | before | after |
  |---|---|---|
  | MW4x4 INTERACT poly, diff | > 150 s (timeout) | 0.4 / 5 / 1.3 GB |
  | MW4x4 INSIDE_EDGE poly, diff | > 150 s | 0.8 / 8 / 1.5 GB |
  | MW4x4 WIDTH poly; AREA poly | > 150 s | 0.3 / 5 / 1.3 GB |
  | MW4x4 INTERACT met1, li1 | > 150 s | 13 / 21 / 2.1 GB |
  | MW4x4 NOT_TOUCH li1, met1 | > 150 s | 18 / 26 / 2.8 GB |
  | MW4x4 COINCIDENT_OUTSIDE_EDGE met1, li1 | > 150 s | 8.6 / 12 / 1.8 GB |
  | MW4x4 WIDTH li1 (2 thresholds) | > 150 s | 7.0 / 12 / 1.9 GB |
  | MW4x4 SPACE met1 (2 thresholds) | > 150 s | 14 / 21 / 2.2 GB |
  | NVDLA top (2.8M placements, routed) INTERACT / edge / SPACE / WIDTH / ENCLOSURE / AREA | not run | 11 / 7.5 / 16 / 6.5 / 15 / 8.5 s engine, 10-20 s wall, 2.1-2.4 GB |
  | MW4x4 XOR met1, li1 | 473,474 variants, 29,227 cells, 56 s wall | 70,894 variants, 15,655 cells, 36 s wall |
  | MW4x4 NOT met1, li1 | 244,683 variants, 42,284 cells, 20 s | 687 variants, 174 cells, 19 s |
  | MW4x4 AND met1, li1 | 3,515 variants, 47 s | 687 variants, 32 s |
  | NVDLA XOR / NOT met1, li1 | 136,159 / 110,344 variants | 18,550 / 457 variants |
- [x] One input file stays open between hierarchical operations (`hier_file_open`, keyed by
  path / size / mtime / inode; `HIERBOOL_FILE_CACHE=0` disables, `ldb_hier_cache_clear()` frees):
  a deck runs hundreds of operations on one design, and reading the file cost more than the
  operation. Not used with `HIERBOOL_LOW_MEM`.
- Note: a SPACE run between two polygons held by different cells is reported by both holders
  (identical boxes). No orientation-independent rule can pick one of them from inside a cell.
  Booleans may likewise emit overlapping boxes. Regions are equal; box counts are not.
- [ ] Open:
  - Two-sided descent. The foreign geometry of an element is gathered as boxes and matched in
    bounded pieces (`ctx_chunk`, 1M boxes; conflicts are additive, Lean `contact_union`), so
    memory stays bounded and no element is ever promoted whole for its size (only magnified
    placements are). The work is still proportional to the foreign geometry inside the element's
    window: two large subtrees that overlap each other would be faster with a dual descent of
    both trees.
  - Array orbit classes: elements of a large array are classified one by one (budget
    `max_elements` = 50M per run); interior elements could share one classification.
  - MAGPARSER still reads a hierarchical result back flattened (H1 `[~]`), so a chain of
    operations is hierarchical per operation, not end to end. Flat inputs (one cell, e.g.
    MW64.oas, SDT16_6x6.oas) gain nothing and load fully; they belong on the flat banded path.
  - `polygons()` (union-find over the held boxes of a cell) and the OASIS read/write are the
    remaining hot spots; plan and evaluation are a few seconds.

### Stage H11 - Pattern grouping of top shapes, cosets, quantization (analysis 2026-12-22)
Proposal: write the top cell's own shapes as cell x layer x placement (new cells holding repeated
groups of met1, of met4, ...), and quantize so that the new cells land on top of each other and of
the placed cells. Analysis only; nothing in the engine changed. Proofs
`lean/HierBoolean/CosetQuant.lean` (no `sorry`; axioms propext / Quot.sound / Classical.choice);
measurements `src/db/regressions/defpdn/coset_census.cpp` on
`~/tiled_35m_60util_wxw_monolithic_pdn.def.gz` (35.7M components, 79 masters, 372 tile copies).

- Model: placement group Z^2 (nm). `Stab T` = translations that leave a pattern T unchanged, a
  subgroup (`stab_add`, `stab_neg`, `stab_lat`). A cell placed at g and at g' sees the same T iff
  g' - g is in `Stab T` (`ctx_coset_iff`): **variants of a cell against T are the cosets of
  `Stab T` that its placements meet**. Clipping to the cell's footprint only merges classes
  (`ctxW_coset`, `ctxW_free`). For two new cells Q1, Q4 the result depends on the relative offset up
  to `Stab Q1 + Stab Q4` (`pair_double_coset`).
- Power grid against itself: feasible, exact, one evaluation. A pattern with periods a, b is the
  array of its unit cell (`recut`), elements disjoint (`recut_unique`), and a Boolean of two
  patterns on a common lattice is the array of the Boolean of the unit cells (`bool_unit`). pdngen's
  grid: unit cell 27.14 x 27.2 um (2 met4 + 2 met5 straps, 10 rails, 10 via stacks, 2 via4), array
  1031 x 1029 for 14,418 top shapes and 12.7M via placements. The translation (13.57, 13.6) um exchanges the
  two nets: net-preserving periods have index 2 in the geometric ones (`colour_swap`). In integer
  coordinates two pitches always have a common period, their lcm (`inter_lcm`); what matters is its
  size: site 0.46 with strap 13.57 gives 27.14 um, with a 27.2 um strap pitch it would be 625.6 um.
- Placed cells against the grid: feasible without quantization. The grid's lattice H has index
  59 x 10 = 590 in the site lattice (`sky130hd_classes`; the 13.57 um geometric period is 29.5
  sites, still 59 phases: `strap_site_phases`; JuliaXLS mesh 120 x 20: `juliaxls_classes`).
  Measured: 35,748,788 placements fall in 26,616 (master, strap geometry in the footprint) classes;
  51% of the placements are under no met4 strap, 60% under no met5 strap.
- Placement error: the DEF's placements occupy 10 cosets of the site lattice, not 1: x off by
  +-1 nm on 20% of the components, y by +-1 nm on 1%, and 346,704 buf_4 at (+109, -51) nm. An
  error that is not a period is a new variant (`jitter_split`); each error value brings its own
  590 classes (`jitter_classes`). Rounded to the site lattice (`snap_jitter`): 9,596 classes
  instead of 26,616, occupied cosets 41,939 instead of 129,309 (a clean lattice allows at most
  79 x 590 = 46,610). Rounding moves geometry by up to half a pitch (`snap_err`), so it is a repair of the
  DEF writer, not something an operation may do to its input.
- Proxy routes: 35,245,807 met1 wires, 2,675 distinct lengths, every one on a rail centre line, so
  the merged top met1 is the 10,296 rails and nothing else. Kept as separate shapes they fall in
  33,121 (length, strap phase) classes (track pitch 0.34 um against 13.57 um: 1357 phases,
  `strap_track_phases`). The top-heavy fallback of H9 counts unmerged boxes; on merged ones this
  layer is not top-heavy.
- Larger pattern groups (a new cell holding placed cells together with its piece of the grid):
  not present in this DEF, and this is where quantization decides. 614,058 of the 637,776 occupied
  27.14 x 27.2 um supercells have distinct contents, even after rounding. No translation keeps more than 27% of the
  placement. The 372 tile copies are laid in bands of 16 or 17 rows at unrelated x offsets; runs of
  cells do repeat (210,060 distinct runs of 32 cells among 35.6M). A group repeated 372 times
  shares its grid context only between copies in the same coset of H: masters placed once per tile
  land in 266 to 297 cosets (uniform model: 590 (1 - (1 - 1/590)^372) = 276). So the proposal's
  premise holds: without quantization the new cells almost never land on the same phase.
- Quantization that works: tile origins on H (59 sites, 10 rows). Then every copy is one variant
  (`quantized_one_variant`) and the cost is under one period per axis per tile (`pad_cost`): at
  most 27.14 um on a 1,452 um tile, 1.9% per axis. With a free tile pitch the count is
  59 / gcd(width in sites, 59) x 10 / gcd(height in rows, 10) (`phase_iff`): 59 is prime, so the
  width is a multiple of 59 sites or all 59 phases occur. This is a constraint on the placer
  (JuliaXLS+Physical), together with a strap pitch that is a multiple of the site pitch.
- Not shown: any gain in run time. The flat GPU path does a 35M-box operation of this deck in about
  a second, and MAGPARSER reads hierarchical results back flattened (H1). The gain would be in
  what is stored and in operations that stay hierarchical end to end.
- [ ] Loader: detect top shapes that form a lattice and hold them as one cell and an array
  (`recut`); take the fallback statistics on merged top geometry.
- [ ] Engine: key a placement's variant by (cell, coset of the foreign pattern's lattice) before
  any geometric query (`ctx_coset_iff`).
- [ ] Generator: tile origins on H; no +-1 nm rounding in the DEF writer.

## 4. Testing matrix (implementation gate per stage)

| Stage | Correctness | Performance/scale | Command/style |
|---|---|---|---|
| H0 | baseline digests captured | RSS/time baseline | `MAGPARSER_LAYER_DIGEST=1`, existing CTR regressions |
| H1 | lift flatten XOR-empty vs legacy flatten | load RSS/time | new `hier_lift_xor` regression under `src/db/regressions/` |
| H2 | AND/OR/NOT/XOR flat-vs-hier XOR-empty on random DAGs + real OASIS | op count, reused evaluations | `src/regress/` case + `db/regressions/klayout_flat_xor.py` |
| H3 | equivalence preserved for every plan choice | cost function decreases/plateaus; no blow-up | plan JSON golden + deterministic replay |
| H4 | emitted hierarchy flattens XOR-empty | output size/reuse metrics | count/area/digest report |
| H5 | single-node == cluster == flat | speedup, network bytes, retries | `cluster/mp/mpcoord.jl --ctr ... --verify cross` |
| H6 | no regressions in quick/full | large OASIS budget | opt-in large tier only |
| H10 | hier == flat (all families), promoted set == Lean conflict set | MW4x4 / NVDLA every family in seconds | `test_hier_min`, `test_hier_topo`, `test_hier_dim`, `db_hierbool --verify`, KLayout regressions |

KLayout use for ground truth: 0.30.3 Python API only (`klayout -b -r`, LD_LIBRARY_PATH as in AGENTS.md). Ruby only via system KLayout 0.27.8 `RBA::`.

## 5. Risks / controls
- **Semantic trap**: "same cell" is insufficient when neighbor/parent context differs; default to conservative flatten-on-interaction.
- **Transform coverage**: OASIS placements include rotations/mirrors/magnification/arrays; start with orthogonal + translation lattice, gate others.
- **Memory**: flat expansion of 800MB OASIS can exceed RAM/GPU; hierarchical path must be streaming and bounded.
- **Performance fairness**: report flat MAGPARSER, hier MAGPARSER, cluster MAGPARSER, KLayout flat/deep separately.
- **Proof/code drift**: Lean model must match executable reference spec; CI-style local check script (`trs/verify.sh` pattern).

## 6. First implementation slice (recommended)
1. H0/H1: lift+flatten-equivalence harness for one large OASIS (`MW_8x8_1L.oas`) and one hierarchical correctness case.
2. H2: hierarchical AND/XOR only, conservative I0/I2 handling, XOR-empty proof against flat.
3. H5 test hardening: run existing `cluster/mp` CTR boolean suite on 2+ real hosts; fix failures before adding hierarchical tasks.
4. Extend to OR/NOT after AND/XOR equivalence is stable.

## 7. User constraints (added)
- Original hierarchy need NOT be retained in general. CTR may request selective preservation:
  - `PRESERVE_HIERARCHY "BlockA"` => BlockA (and its LVS-relevant identity) must be preserved through hierarchical ops.
- LVS goal: combine MAGPARSER with NETGEN for LVS; combine with NAUTY graph isomorphism for GPU-based LVS.
- Regression targets: SKYWATER130 and 3DIC designs with TSVs.

## 8. LVS / graph-isomorphism plan (next stages)
- H-LVS1: extract device/net graph from hierarchical layout (MAGPARSER CONNECT/DEF/LVS graph hooks) with stable cell IDs for preserved blocks.
- H-LVS2: emit Netgen-compatible netlist/graph; run Netgen LVS baseline for Sky130 regressions.
- H-LVS3: canonicalize graphs (NAUTY) for isomorphism; map NAUTY partition/refinement to GPU-friendly batching (cell-level parallelism) while keeping Netgen as golden reference.
- H-LVS4: regression suite: Sky130 stdcell/analog blocks + 3DIC TSV stack (GDS/OASIS + CDL/DEF). Pass = netlist isomorphic (NAUTY) and Netgen LVS clean.
