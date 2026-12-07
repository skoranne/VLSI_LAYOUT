# Review resolution: W3 (box engine)

Scope: the box Boolean engine: `design_*_impl.f90`, `geometry.f90`, `measure.f90`,
`interaction.f90`, `pnummerge.f90`, `gpu_pnummerge.f90`, `RLEMerge.f90`, `rtree.f90`, `morton.f90`,
`gpu_morton_sort.f90`, `gpu_morton.cu` and `boost_polygon_api.*`.

Branch: `worktree-agent-ac4ee7abd636c37b5`, based on master `334dac5`.

Tests live in `src/regress/review/w3/`. Run them with `bash run.sh [MAGPARSER.exe]`; the exit
status is the number of failures. `run.sh` builds two unit executables through new
`test_box_predicates.exe` and `test_w3_units.exe` targets in `Makefile.nvf` and `Makefile.ifx`.

Edits outside the owned files, each kept minimal:
- `design.f90` (the parent module):
  - interfaces: `status` arguments, and the `LayersAliased` interface;
  - a new `Layer%overlap_merged` component and the `layer_raw_area_i64` helper;
  - `PerformUnion`, `PerformPolygonUnion` and the small-path heal in `EnsureLayerHealed` now set
    `overlap_merged`.
- `Makefile.nvf` and `Makefile.ifx`: two test targets.

## Items

### W3-1 Defensive aliasing in the Calculate* routines: FIXED
- **Problem:** if the output layer is also an input (`X = X op Y`), the routine cleared or
  overwrote the input while still reading it. `m:x = m:x INTERACT d:ndiff` gave a wrong result,
  and some cases segfaulted.
- **Resolution:**
  - New `LayersAliased(A,B)` function (`design_device_impl.f90`).
  - `CalculateAND`, `CalculateNOT`, `CalculateTopologicalSelect` (all selectors),
    `CalculateGROWLayer` and `CalculateSingleLayerAND` are now thin wrappers. When the output
    aliases an input, the body computes into a scratch layer, which is then `swap_layer`ed into
    the output.
  - `CalculateOR`, the Boost path, `CreateEXTENT` and the frame functions already gathered into
    temporaries. SHRINK writes only through `CalculateNOT`.
  - The interpreter-level guard in `controlparser.f90` belongs to W1.
- **Test:** `alias.ctr` covers in-place INTERACT, AND (aliased operand first and second), NOT
  and GROW, each XORed against the same op into a fresh layer.
  - Baseline: segfault (rc=139).
  - Now: PASS.

### W3-2 CalculateSingleLayerAND (CTR keyword `AND`): FIXED (computing path) / PARTIAL (interpreter)
- **Problems found:**
  - early returns left a stale output;
  - the output was marked HEAL when it was not healed;
  - `omt_pack` sorted the whole allocation instead of `1:N`;
  - `SearchTree` silently stopped at 65536 leaves;
  - `n_alloc` was never set;
  - on any healed input it printed a warning and returned an empty layer with exit 0.
- **Resolution:** a rewrite as `single_layer_and_body`:
  - The output is cleared first.
  - The input is packed over `1:N` only, with the tree rebuilt.
  - The GPU or CPU interaction count gives an early exit.
  - A parallel self-query uses the shared R-tree iterator (W3-3), with no leaf limit.
  - The output is assembled with `n_alloc` set, then healed by `EnsureLayerHealed`, so the HEAL
    mark is true.
  - A new `Layer%overlap_merged` flag records whether healing actually merged overlapping
    interiors. Every merge site sets it (`MergeHealLayer`, `PerformUnion`, `PerformPolygonUnion`,
    the small-path heal) and `ClearLayer`, `CopyLayer` and `swap_layer` carry it.
  - On an already-healed input:
    - never overlapped: the self-overlap is genuinely empty, so the result is empty with status 0;
    - overlaps merged: the answer can no longer be computed, so the output is cleared and the
      routine returns `status=1`, or stops with a clear `ERROR` when the caller passes no
      `status` (the interpreter does not).
- **Limitation (PARTIAL):** the interpreter heals every design layer on load (`PNumLoop` in
  `magparser.f90`) and after OR/OR2 (`PreprocessLayer`). Through a CTR the keyword therefore
  only ever sees healed layers: it now fails loudly instead of returning a wrong empty result.
  Making it compute through a CTR would need the loader or interpreter to keep the drawn boxes,
  which belongs to the loader and W1.
- **Test:**
  - `test_w3_units` checks:
    - unhealed input: area 2900, disjoint output, HEAL set;
    - in-place use;
    - merged input: status 1 and the output cleared;
    - disjoint healed input: empty, status 0.
  - `single_and.ctr`: disjoint layer, empty result, rc 0.
  - `single_and_merged.ctr`: rc ≠ 0 plus an `ERROR` line. The baseline returned rc 0 with an
    empty layer, so this check FAILs on the baseline.

### W3-3 R-tree DFS overflow policy: FIXED
- **Problem:** each CPU traversal had its own explicit stack. Some silently dropped children on
  overflow (topological select, `classify_*`, `SearchTree`); others called `error stop`.
- **Resolution:** one shared CPU iterator in `rtree.f90`: `RTreeQueryStart` /
  `RTreeQueryNextLeaf` / `RTreeMbrMeets`, with stack `K_RTREE_DFS_STACK = 1024`.
  - It is documented to bound a LIFO DFS at 1 + (h−1)(F−1) entries: ≤ 226 for fan-out 16, ≤ 631
    for 64. It cannot overflow on a tree built by `BuildRTree`.
  - On overflow it sets a flag, and callers fail loudly through `RTreeDfsOverflow` (ERROR line
    plus `error stop`).
  - Converted to the iterator: AND CPU, the NOT CPU DFS, `FilterLayer`, `PerformMerge`,
    `PerformMergeWithOverlapDetection`, `FindSingletonsCPU`, `ComputeInteractionsCPU`,
    `SelfTestTheTree` and the single-layer AND.
  - The topological select and `classify_edge`/`point_against_B` keep their own loops (their
    pruning differs) but use the same depth, and overflow there fails loudly instead of skipping.
  - The GPU kernels keep their per-thread stacks with the overflow flag and CPU fallback.
  - The MBR tests are written out inside the iterator. A first version called `RTreeMbrMeets`
    for every child. nvfortran does not inline across modules, so that call made
    `pnum.edges_cpu` and `not.cpu` about 2x slower. The table below is from SDT_oasis on CPU
    with 4 threads, using `MAGPARSER_PHASE_TIMERS`. Its last column is the shipped version,
    measured after the change. The baseline and shipped columns are one paired run; the middle column is from an earlier paired run (its baseline wall clock was 22.8 s, on a host with load average about 50).

    | phase            | baseline | first version (call per child) | inlined (shipped) |
    |------------------|---------:|-------------------------------:|------------------:|
    | `pnum.edges_cpu` |  4.3 s   |                        10.0 s  |   4.3 s           |
    | `not.cpu`        |  3.7 s   |                         6.3 s  |   3.5 s           |
    | `pre.pnum`       |  5.1 s   |                        11.3 s  |   5.3 s           |
    | wall clock       | 18.4 s   |                        32.8 s  |  18.8 s           |
- **Test:** `test_w3_units`:
  - the iterator equals brute force over 400 random open and closed queries;
  - a tree with 1100 children per node reports overflow.

### W3-4 gpu_offload_enabled: FIXED
- **Problem:** the `omp_in_parallel()` early return came before the `OMP_TARGET_OFFLOAD=DISABLED`
  check. Frame-tile workers could launch GPU kernels in "CPU mode", and the environment was read
  on every call.
- **Resolution:** a new `gpu_offload_mode()` reads the environment and device count once, caches
  them (critical section plus atomic publish), and logs the chosen mode once (`INFO: GPU offload
  off: box kernels take the CPU path`). DISABLED and no-device are checked before the
  parallel-region rule.
- **Test:** `cpugpu.ctr` is run with DISABLED and with MANDATORY:
  - the `LAYER_DIGEST` lines must be identical;
  - the CPU log must contain the CPU-path line. The baseline FAILs this check (no such log).

### W3-5 int32 overflow widening: FIXED
- **Changes** (differences taken in int64, areas and perimeters in real64 or int64):
  - `box_area`, `box_area_vectorized`, `box_perimeter` and `is_square`.
  - `box_scale`: int64 with saturation to int32; `bscale = 0` is a no-op.
  - `ApplyTransform`: saturating, and an invalid box is returned unchanged instead of
    `error stop` inside a pure elemental kernel.
  - Sort centres: `insertion_sort_boxes`, `quickselect_boxes_STR` and `quicksort_boxes_STR`.
  - `measure.f90` area and perimeter.
  - `gpu_pnummerge` w/h; `RLEMerge` w/h.
  - Morton key: new `MortonKeyBox` with an int64 centre, an XOR 2^31 bias, a 32-bit interleave,
    and the top bit flipped so signed order equals the unsigned C++ (`gpu_morton.cu morton_key`)
    order. `build_aux_array` uses it. Order is unchanged for non-negative coordinates below 2^30.
- **Test:** `test_w3_units` covers:
  - area, vectorized area and perimeter of a 4e9-wide box;
  - `MeasureDisjointBoxes`;
  - `box_scale` saturation and exactness;
  - Fortran key order equal to the C++ sort over the full int32 range.
- **Baseline** (`GeometryModule` from HEAD, built separately): `box_area = -2.9e11`,
  `box_perimeter = -5.9e8`, `box_scale x2 = -294967296`.
- **Not mine, still int32** (owners should widen): `boxmerge.f90:392-394`,
  `compact_layer.f90:211/303/337/754` and `controlparser.f90:395/438`.

### W3-6 Boost.Polygon C API errors: FIXED
- **Problem:** a C++ exception (`bad_alloc` …) could cross the `extern "C"` boundary and cause
  `std::terminate`. A NULL return became a silently empty layer, or an `error stop` without a
  reason.
- **Resolution:**
  - The C side:
    - Every allocating entry point (`PerformBoostPolygonMergeAlloc`, `…OperationAlloc`) is a
      try/catch wrapper.
    - On failure it returns NULL and sets `outN=0` and `*status` (`BOOSTPOLY_ENOMEM` /
      `EXCEPTION` / `EINVAL`).
    - It keeps a per-thread message, read with `BoostPolygonLastError()`.
    - The legacy non-Alloc wrappers pass `status=NULL`.
  - The Fortran side:
    - `MergeBoxesUsingBoostPolygon` and `OperateBoxesUsingBoostPolygon` take an optional
      `status` and print `ERROR: …: Boost.Polygon failed (status N): <message>`.
    - `CalculateBoostOperation(…, status)` clears the output on failure and returns the status,
      or stops when no status is passed. It also now calls `LayerDeviceRelease` before replacing
      the output boxes, and resets `root_index` and `overlap_merged`.
  - The `gpu_morton.cu` CPU sorts gained try/catch, returning 1 for `bad_alloc` and 2 for other
    exceptions.
  - The 100k×100k output tiling is documented as kept on purpose, because digests depend on it.
  - Test hook: `MAGPARSER_BOOST_FAIL=1`.
- **Test:** `boost_fail.ctr` with the hook must give rc ≠ 0, the message, and no
  `terminate called`. The baseline FAILs (rc 0).

### W3-7 Touch semantics: FIXED
- **Problem:** `box_not_interact` was not the negation of `box_interact` for edge and corner
  contact.
- **Resolution:**
  - Documented semantics (`geometry.f90`):
    - overlap = interiors intersect;
    - interact = overlap or a shared edge segment of positive length (corner contact does not
      interact);
    - the `not_*` forms are exact negations.
  - PNUM connectivity is closed (corners connect), and that is documented too.
  - `box_not_overlap` is public.
- **Test:** `test_box_predicates.f90`: named cases plus an exhaustive 4×4-grid check of
  negation, symmetry and overlap ⇒ interact. Against the baseline `GeometryModule` it reports
  401 failing checks.

### W3-8 error stop: FIXED (reachable ones) / list of the rest
- **Converted:**
  - `design_boolean_impl` 189-200: the capacity checks were unreachable (the output is sized
    from the per-thread counts), so they are removed.
  - `pnummerge` "No PNUM processing without RTree": a missing tree is now built locally.
  - `rtree` `SearchTree` overflow: the routine is gone (W3-3).
  - `geometry` `ApplyTransform`: returns the box unchanged.
  - Boost (W3-6) and single-layer AND (W3-2) now return a status.
- **Left on purpose:** they are allocation failures, corrupt-state detectors or GPU result
  overflows, where continuing would give a wrong result:
  - allocation failures: `design_boolean_impl` 78/223/601, `design_topo_impl` 136/313/425/501,
    `design_impl` 476;
  - `RTreeDfsOverflow` and the `SelfTestTheTree` failure;
  - the GPU overflow checks: `interaction.f90:335`, `gpu_pnummerge` 157/168/222/298 and
    `RLEMerge` 189/197;
  - `device_registry` stale-data checks;
  - `measure` (more than 2^31 boxes, invalid box);
  - `design_impl`:
    - invalid-box checks 113/233/243/340;
    - "Construct RTree" 140;
    - frame tempLayer-empty checks 770/773/928/938;
  - the no-status fallbacks of the Boost and single-AND wrappers.

### W3-9 Dead code removal: FIXED
- **Removed** (each confirmed unused by a repo-wide grep first):
  - `interaction.f90`:
    - the `WORK_IN_PROGRESS` block (`PerformMergeGPU_OMP`);
    - `ComputeSelfCheckGPU`;
    - `ComputeANDPairsCountGPU` and `ComputeANDPairsFillGPU`;
  - `SortBoxesDirectOld` and `SortBoxesIndirectOld`;
  - `heal_boxes3`, `old_heal_boxes` and `quicksort_boxes_STR_old`;
  - `CalculateTotalNodesOld`, `SearchTree` and `SearchTreeRecursive`;
  - `RemoveIdentical`, `RemoveIdenticalBoxes` and `is_identical`;
  - `CalculateOverlapCount` and `CalculateSingletonCount`.
- **Kept:** `PerformMergeGPU`, which `test_interaction.f90` and `test_omp1.f90` use. It received
  the closed-leaf (`<=`) fix and an int64 w/h.

### W3-10 CalculateFrameFunction2 allocatable-component copy: FIXED
- **Problem:** the parallel loop did `grids(r,c) = gridA%layer_boxes(k)` (a defined
  `Layer = Box` assignment that allocates a Layer and runs its preprocessing) once per cell.
- **Resolution:** a private `type(Box) :: cell_box` is passed to `FilterLayer`, and the `grids`
  arrays are gone. `CalculateFrameFunction1` (task loop) got the same fix. Results are
  unchanged: the quick-tier digests are identical.

### W3-11 gpu_morton_sort.f90:143 rc ignored: FIXED
- **Resolution:**
  - `SortBoxesHost` and `SortBoxesDirect` check the C++ sort rc and fall back to `omt_pack` with
    a WARNING.
  - `SortBoxesIndirect` falls back to the identity permutation with a WARNING.
  - The C++ sorts now catch exceptions (W3-6).

## Verification

- `src/regress/review/w3/run.sh`:
  - new binary: 9/9 PASS;
  - baseline binary: 4 FAIL (`alias_inplace_ops` segfault, `single_and_merged_layer_fails_loudly`,
    `boost_failure_reported`, `cpu_mode_logs_cpu_path`).
  - The unit executables use new APIs, so their "before" evidence comes from the baseline
    `GeometryModule` build described in W3-5 and W3-7.
- Quick regress tier, `--modes cpu,gpu` (`regress.py run --tier quick`):
  - before: 56 PASS, 8 FAIL; after: 56 PASS, 8 FAIL.
  - The same 8 fail on HEAD too:
    - `ovlp_sq_gds`, `hier_ovlp` and `hier_fft16` in both modes (known failures);
    - `snapround_quick` and `persian_quick`, because `TRAPFIG.exe` and `RICTCMP.exe` are not
      built in the worktree.
  - `regress.py compare` against the baseline: all 64 entries `[SAME]`, so **no digest changed**.
    No change was expected:
    - the AND keyword is not used by any regress CTR;
    - Morton order changes only for coordinates at or above 2^30 or negative centres, and no
      quick case has those.
  - Timings on this shared host (load average about 50) are noise. The paired SDT_oasis
    measurement is in W3-3.

## Found, not mine (for the owners)

- `rpc_server.f90:271` maps the RPC op `MERGE` to `CalculateSingleLayerAND` (the self-overlap).
  It should be `CalculateBoostOperation(…, K_BOOST_CONTROL_MERGE, …)`.
- `controlparser.f90`:
  - In a CTR without `var temporary_layers 2`, an op whose output is empty and is then read by
    the next op fails with `CRITICAL I/O FAILURE … 'OLD' specified for file which does not
    exist`: the empty layer is never spilled.
  - `var temp_folder` is not environment-expanded; only `decl` and `exec` lines are.
