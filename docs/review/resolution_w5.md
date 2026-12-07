# Review resolution: W5 (C++ layout DB, build, tests, CI)

Review: `docs/REVIEW_2026-12.md` (master 334dac5). Branch `worktree-agent-a370ecbcaf60823b1`.
The regression runner is `src/regress/review/w5/run.sh [MAGPARSER.exe] [WORKDIR]`: exit 0 means all
pass, and it prints one PASS/FAIL line per test.

On master, the fuzz/bomb suite (`src/db/regressions/fuzz/run_fuzz.sh`) reports **53 failures**:
- std::terminate / bad_alloc;
- 1.5 GB RSS and ASan timeouts from a few hundred bytes of input;
- stack overflow at depth 5000;
- a duplicate GDS cell that was accepted.

On this branch it reports **0 failures**: every bomb ends with a clean error at 4 to 12 MB RSS.

## Top-6: the C++ readers crash or exhaust memory on tiny hostile input

| ID | Problem | Resolution | Test | Status |
|---|---|---|---|---|
| Top-6a | A C++ exception crosses `extern "C"` and calls `std::terminate` (none of the 59+ entry points had try/catch). | New `src/db/ldb_guard.hpp` with `LDB_API_TRY` / `LDB_API_CATCH*`, applied to all 97 C entry points (layoutdb, layoutdb_hier, array_synth, oasis_model_writer, oasis_sidecar, oasis_tables, def_probe, net_xcheck, oas_nets, prop_oasis_writer). An exception becomes the function's error value, the error buffer is filled where there is one, and the message is available from the new `ldb_last_error()` (thread-local) in `layoutdb.h`. `ParseError` now derives from `std::exception`. | `run.sh`: `magparser_bomb_cblock_big` (master: `terminate called … bad_alloc`, rc 134; now: "OASIS parse error … CBLOCK uncomp-byte-count …", rc 1) and fuzz modes 0-8 | FIXED |
| Top-6b | An unbounded repetition count reached 6.5 GB RSS. | `oasis_codec.hpp`: `read_repetition` caps each dimension at 2^31 (`kMaxRepDim`), reads spacings with `u63()`, requires an irregular count to fit in the remaining bytes, and checks that the farthest lattice corner fits. `oasis_parser.hpp` `Parser::charge` enforces a shape budget, `LDB_MAX_SHAPES` (default: half of physical RAM / 48, at least 1e8). | fuzz `bomb_rect.oas`, `bomb_dim.oas` (master: 1.5 GB plus an ASan timeout; now about 4 MB and a clean error); `magparser_bomb_bomb_rect` | FIXED |
| Top-6c | A CBLOCK can claim 2^42 bytes. | `cblock_sizes_ok()`: `uncomp_len` must not exceed `min(4 GiB, 1032*comp_len + 64)`, which is the deflate maximum ratio. It is checked before any allocation in `oasis_parser.hpp`, `oasis_rec.cpp` and `oasis_tables.cpp`. | fuzz `cblock_big.oas` | FIXED |
| Top-6d | Signed overflow in repetition and coordinate arithmetic (UBSan). | `Reader::add` / `Reader::mul` are checked with `__builtin_*_overflow` and fail with "coordinate overflow". They are used for modal coordinates, point lists, repetitions and repetition×shape bounding boxes (`rep_range`). Layer, datatype, text type and property refnums above `INT_MAX` are parse errors (`int31()`). Placement mag/angle must be finite with mag > 0. | fuzz `ovf.oas`, `layer_big.oas`, `ptlist_count.oas`, plus 2 × N mutations under UBSan | FIXED |
| Top-6e | Hierarchy recursion has no depth limit (ASan stack overflow at depth 100k). | `ldb_limits::check_depth` (`LDB_MAX_DEPTH`, default 1000) in `ldb_flat_walk_cell`, `hier_iter_cell`, `cell_extent_flat`, `hier_subtree_live`, `flat_counts` and `print_tree`. The cycle guard is a vector of cell pointers rather than a `set<string>` copied per level, and the child cell is resolved once per instance. | fuzz `deep.oas` (a 5000-level chain: "hierarchy deeper than 1000 at C1000"), `cycle.oas`, `dag.oas` | FIXED |
| Top-6g | A fuzzer-found 1104-byte file (`slow_1_56_m1.bin`): a 40-level DAG that flattens to 1.6e12 placements. Flat walks streamed it until the caller stopped them: 1.4 s (plain) to the 2e7 callback cap, and more than 120 s under ASan. | New `ldb_check_flat_work` (`layoutdb.cpp`, also called from `ldb_iterate_boxes_hier`). It computes a memoized, saturating count of flat placements + shapes in O(cells + instances) and, before the walk starts, throws when the count exceeds `LDB_MAX_FLAT`. The library default is **0 = unlimited**, so flat streaming of 1e10+ shapes is unchanged; the fuzz harness sets 4 × its callback cap. The ASan slowdown was ASan's fake stack (`detect_stack_use_after_return`, about 50 µs per recursive placement compared with 0.9 µs without it), so the fuzz scripts now turn that option off. | `run_fuzz.sh`: fixed input `regressions/fuzz/slow_1_56_m1.bin` (OASIS bytes; .bin because *.oas is Git-LFS), which must end in under 2 s under ASan (`ASAN_LIMIT_S`); it is now rejected in 0.03 s | FIXED |
| Top-6f | Boost.Polygon calls have no exception barrier. | Not done: `src/boost_polygon_api.cpp` is outside W5's files (it belongs to the Manhattan engine owner). The same `LDB_API_TRY` pattern applies. | none | DEFERRED (other workstream) |

## Stability

| ID | Problem | Resolution | Test | Status |
|---|---|---|---|---|
| Stab-tmp | `/tmp` names are predictable (`/tmp/ldb_kl_<pid>.rb`, `ldb_boxes_<pid>_<seq>` with a non-atomic counter). | `layoutdb.cpp`: `ldb_tmpdir()` (`$TMPDIR`, else `/tmp`) and `ldb_mktemp()` using `mkstemps`. `spill_compact_to_disk` uses `std::atomic` seq + `mkstemps` + `fdopen`. | `run.sh` `tmp_names` | FIXED |
| Stab-kl | `system("klayout … in=\"<path>\"")` can be injected. | `run_klayout_convert` starts `klayout -zz -rd in=… -rd out=… -r script` with `posix_spawnp` (argv, no shell), sends stdout/stderr to /dev/null and waits with `waitpid`. The script and output GDS are created with `mkstemps` and unlinked on failure. | `run.sh` `klayout_argv`: a file named `a"$(touch PWNED)".oas` creates `PWNED` on master but not now | FIXED |
| Stab-cstats | `cblock_stats` was process-global, so the INFO line mixed files. | `Parser::cstats` is per file. `decompress_cblock*` take an optional `CblockStats*` and update both the global and per-file counters under the mutex. `CblockSource` reports through it. | INFO line of `db_oasinfo`; selftest | FIXED |
| Cons-dup | A duplicate cell name was accepted by the GDS reader but rejected by OASIS. | `gdsii.cpp`: a second STRNAME with the same name is an error ("GDSII structure 'X' is defined twice"). | fuzz `dup_cell.gds` / `dup_cell.oas` | FIXED |
| Cons-path | GDS PATHTYPE 1 (round ends) was silently read as square ends. | `gdsii.cpp` counts such paths and prints a WARNING. The ends are still square: the flat box model has no round caps. | manual (warning text) | PARTIAL |
| Cons-abs | GDS ABSMAG / ABSANGLE (STRANS bits 0x0006) were ignored silently. | A WARNING with the count. The transforms are still applied as relative. | manual | PARTIAL |

## Efficiency (memory)

| ID | Problem | Resolution | Test | Status |
|---|---|---|---|---|
| Eff-oasraw | OASIS input is held twice (heap copy plus mmap). | `oasis.cpp` keeps the mapping (`f->oasis_raw_from_map`). `oasis_model_writer.cpp` writes back from `oasis_raw` or the map. | `run.sh` `lossless_oas` (byte-identical write-back) | FIXED |
| Eff-gdsrec | GDS is copied record by record, even in low-memory mode. | `gdsii.cpp` stores no record copies (`gds_raw_len`). `ldb_write_gdsii` writes the mapped bytes. | `run.sh` `lossless_gds` | FIXED |

Peak RSS when opening (fuzz harness, mode 0), master compared with this branch:

| File | Master | This branch |
|---|---|---|
| `bsc_julia/.../FullLLMEngine_Qwen.gds` (162 MB) | 2.27 GB, 5.6 s | **0.76 GB, 1.6 s** |
| `bsc_julia/.../Pot3DStencil.gds` (27 MB) | 318 MB | **151 MB** |
| `/scratch1/.../ROTATION/MW_R000.oas` (24 MB, CBLOCK-compressed) | 1.575 GB | **1.551 GB** |

`MW_R000.oas` stays at 1.55 GB on this branch for two reasons:
- its peak is the decompressed model, about 75M shapes;
- the raw file is only 24 MB.

The flat walk and extent figures are the same. Wall times are noisy, because the machine load was about 60.

*Caveat:* the OASIS/GDS write-back now reads from the mapping. If the input file is truncated or
rewritten while it is open, the write-back sees the new bytes. Before this change it wrote a private copy.

## Long-term maintenance (build, tests, CI)

| ID | Problem | Resolution | Test | Status |
|---|---|---|---|---|
| Mnt-deps | `DEPENDENCIES.txt` is missing about 20 module edges. | Added the 20 edges (12 rule lines). The `systeminfo.o` edge on `version_mod.o` was dropped because the module is not `use`d. New `src/tools/check_deps.py` (exit status = number of missing edges; `--suggest`) runs in `make check-deps`. | `run.sh` `check_deps` (0 missing; master: 20) | FIXED |
| Mnt-dbmk | `db/Makefile` header dependencies are incomplete. | `-MMD -MP` on CORE_OBJS, `lefdef_model.o` and `oasis_rec.o` (now an explicit rule), with `-include *.d`. `ldb_guard.hpp` is listed. The `print-core-srcs` and `print-ldflags` helpers are used by the fuzz harness and run.sh. | build | FIXED |
| Mnt-ver | `version_mod` is regenerated on every git index change, which rebuilds almost everything. | `src/tools/gen_version_mod.sh` writes `git describe --always --dirty` to a temp file and replaces `version_mod.f90` only if `cmp` differs. All four makefiles use `version_mod.f90: FORCE`. A second `make -f Makefile.nvf MAGPARSER.exe` recompiles nothing. | `run.sh` `version_mod` | FIXED (a clean↔dirty change still rebuilds once, by design) |
| Mnt-check | `make unit_test` builds the tests but does not run them. | `src/check.mk`, included by Makefile.nvf/ifx/gfortran (Makefile.mac not changed). It provides `make check` = `check-deps` + `check-unit` (builds and **runs** `CHECK_UNIT`, so any nonzero exit fails) + `check-db` (run_fuzz.sh) + `check-review` (`regress/review/*/run.sh`). `check-nodata` is the CI subset. `CHECK_UNIT_SKIP` lists tests a compiler cannot build. | `make -f Makefile.nvf check-unit` | FIXED |
| Mnt-13 | 13 `test_*.f90` programs can never fail. | They are now self-checking (`error stop` on a wrong result): test_size, test_hash_table, test_datastructures, test_boxmerge, test_morton, test_alloc_issue, test_memoryallocator, test_rectboolean, test_omp1, test_bitonic, test_qsortgpu, test_qsortgpu2, test_viewer_index. Changes made along the way: test_omp1 (see the status column); test_datastructures tested a `RingBuffer` that no longer exists (it is now a UnionFind test); `rectboolean.f90` did not compile (renamed module, kind mismatch); test_boxmerge fed overlapping input to a routine that requires non-overlapping input. | `make check-unit` | FIXED, with one nvfortran exception: `test_qsortgpu` does not compile ("Missing branch target block"), so Makefile.nvf skips it via `CHECK_UNIT_SKIP`; `test_qsortgpu2` covers the same sort. Once `test_omp1` checked its result, it exposed a real bug: the atomic counter was implicitly firstprivate in the `target` construct, which gave 0 edges on the host and CUDA_ERROR_LAUNCH_FAILED on the GPU. It is now mapped explicitly and the test passes in both modes (2514 edges). |
| Mnt-skip | Missing inputs are reported as SKIP, so a fresh clone "passes". | `regress.py --strict`: a missing CTR, OASIS input or db tool is a FAIL. The default is unchanged. A missing db tool is now a failure instead of a Python crash. | `test_regress_py.py` | FIXED |
| Mnt-xfail | The quick tier has 3 known failures, so it never exits 0. | `KNOWN_FAILURES` = {ovlp_sq_gds, hier_ovlp, hier_fft16}. These print XFAIL and are not counted; XPASS is reported. | `test_regress_py.py`; quick-tier run | FIXED |
| Mnt-digest | `compare_digests` collapses repeated CTR lines. | Digests are keyed by `(line, layer, occurrence)` (`keyed_digests`, `common_prefix`). | `test_regress_py.py` | FIXED |
| Mnt-CI | There is no CI. | `.github/workflows/ci.yml`: ubuntu-24.04, gfortran, db with NVCOMP=0, `Makefile.gfortran MAGPARSER.exe`, `make check-nodata`, then the review run.sh scripts (non-blocking). `src/tools/ci_local.sh` runs the same steps locally. | not run on GitHub (no push) | PARTIAL: written, not yet exercised on a hosted runner |
| Mnt-paths | The makefiles hard-code `/scratch1` and `/home` paths. | Makefile.nvf: `EXTRA_LIBDIR ?=` (the `-L` is added only if the directory exists) and `BOOST_DIR ?=`. GLFW/NVCOMP already used `?=`, as did ifx/gfortran/mac. Defaults are unchanged. CTRs and scripts are outside W5's files. | build | FIXED for the makefiles |

## Verification (GB10, nvfortran 26.1, Makefile.nvf)

| Check | Master 334dac5 | This branch |
|---|---|---|
| `src/regress/review/w5/run.sh` | n/a | 14 PASS, 0 FAIL |
| `db/regressions/fuzz/run_fuzz.sh` (bombs plus 2×20 mutations) | 53 FAIL | 0 FAIL |
| `db_oasis_selftest` | 169 pass / 0 fail | 169 pass / 0 fail |
| `db/regressions/xor_regression.sh --quick` | n/a (see note 1) | PASS=12, FAIL=0 (see note 2) |
| `make -f Makefile.nvf check-unit` | did not exist | 20 tests PASS (test_qsortgpu skipped on nvf) |
| `tools/check_deps.py` | 20 missing edges | 0 |
| quick tier, cpu (`regress.py run --tier quick --modes cpu`) | 27 PASS, 8 FAIL (see note 3) | 30 PASS, 2 FAIL (see note 4), 3 XFAIL |
| `regress.py compare` master → branch | | 0 cases differ |

Notes:
1. The master copy was extracted with `git archive` outside the repository, so the script's paths did not resolve.
2. Seven KLayout XOR checks print SKIP. The script calls `Layout#each_layer`, which KLayout 0.28.16 does not have. This is not caused by this change.
3. Three of the eight are the known failures. The others are boolean_ops and coverage_fast, which are path artifacts of running from /tmp, db_xor_quick, and two missing executables.
4. Both failures are `TRAPFIG.exe` / `RICTCMP.exe` not being built. They are not built on master either.

`test_contour.exe` is not in `CHECK_UNIT` because it needs a `.bin` layer dump as input.

## Not done / risks
- The Boost.Polygon exception barrier (Top-6f) is in another workstream's file.
- PATHTYPE 1 round ends and ABSMAG/ABSANGLE produce warnings only.
- The default `LDB_MAX_SHAPES` rejects designs with more than about RAM/96 flat shapes; on GB10 that is about 1.3e9. Raise it with the environment variable.
- The depth cap of 1000 rejects hierarchies deeper than 1000 levels (`LDB_MAX_DEPTH`).
- `-MMD` `.d` files appear in `src/db` and are untracked.
