# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

The main project guide is `AGENTS.md`; it covers build targets, workflow, ground-truth tools,
architecture and gotchas, and is imported here so it isn't duplicated:

@AGENTS.md

Machine-specific toolchain notes (ifx/Lmod, Julia, Lean) are in `ENVIRONMENT.md`. The user guide for
CTR control-file syntax and MAGVIEWER is `user_guide.md`. The engine's execution pipeline and CTR
interpreter are described in `src/CLAUDE.md`; read it before changing anything in `src/`.

A whole-tree `git status` takes minutes here, even with `-uno`; always limit it to paths (`git status -- CLAUDE.md src/foo.f90`).

## Additional build targets not covered in AGENTS.md

AGENTS.md describes the Linux `Makefile.ifx`/`Makefile.nvf` builds. `src/` has three more makefiles:

- `src/Makefile.mac`: macOS with Intel classic `ifort` 2022.2.1
  (`/opt/intel/oneapi/compiler/2022.2.1/mac/bin/intel64/ifort`). Run `make -f Makefile.mac all` from `src/`.
  `db/liblayoutdb.a` is a FORCE dependency, so every MAGPARSER/MAGVIEWER link re-runs `make -C db` and
  relinks. It includes `check.mk`, so `make -f Makefile.mac check-nodata` works; `test_omp1` and
  `test_qsortgpu*` are skipped there (`CHECK_UNIT_SKIP`).
  Options: `DEBUG=1`, `STRICT=1` (`-stand f18` + runtime checks), `USE_HDF5=1`. Paths you can override:
  `BOOST_DIR`, `SNAPPY_PREFIX` (Intel Python env), `ZSTD_PREFIX`, `GLFW_PREFIX`.
  - The macOS build adds `omp_target_host.o`, because macOS libiomp5 has no `omp_target_*` routines.
    Code guarded by `__APPLE__ && __INTEL_COMPILER` works around ifort crashes, such as the parallel
    `CalculateNOT`.
  - `target teams distribute parallel do` cannot run on the host with this runtime: libiomp5 dies with an
    integer divide by zero in `__kmpc_dist_for_static_init_4`. The library reaches such loops only when
    `omp_get_num_devices() > 0`; guard any new host-side use (tests included) the same way or with
    `__APPLE__ && __INTEL_COMPILER`.
  - To run MAGPARSER on macOS set `ulimit -s 65532` and `OMP_STACKSIZE=1G`. The executables carry rpaths to
    `SNAPPY_PREFIX/lib` and `ZSTD_PREFIX/lib`, so `DYLD_LIBRARY_PATH` is not needed; do not export it, since
    Python and Julia segfault with the Intel Python env on it.
  - Regression scripts must not assume GNU tools: macOS has no `timeout` or `nproc`, `/usr/bin/time` takes
    `-l` rather than `-f`, `date` has no `%N`, `ulimit -v` is refused, and BSD `xargs -I` caps the
    replacement at 255 bytes. `db/regressions/fuzz/run_fuzz.sh` shows the portable forms.
- `src/Makefile.gfortran`: CPU-only GNU Fortran build for hosts that can use neither nvfortran nor ifx.
  Build it serially (`make -f Makefile.gfortran MAGPARSER.exe`), because `DEPENDENCIES.txt` does not
  list every `.mod` edge.
- `src/Makefile.amd`: ROCm (`amdflang` + `hipcc`) build for MI300A/MI350. Syntax-checked only; it has
  never been compiled with the real toolchain.

## MAGVIEWER (GLFW + OpenGL 3.3 core + Dear ImGui)

- `magviewer.f90` is the Fortran front end. It draws through a C `viewer_gfx_*` renderer API in
  `viewer_gl.c` (OpenGL 3.3 core, which macOS requires), plus `viewer_font.f90` and `viewer_tiles.f90`.
- `viewer_ui.cpp` holds the menus, layer panel, LLM assistant prompt bar and MCP server. It is built
  through `src/viewer_ui.mk`, which all three platform makefiles include, and needs libcurl and zlib.
  Vendored code is in `src/third_party/` (imgui, nlohmann/json); see `src/third_party/README.txt`.
- On macOS, `MAGVIEWER.exe` links without `-L` to the Intel Python env: that env's older libc++
  crashes the ImGui/json code. It uses rpaths instead of `DYLD_LIBRARY_PATH`. GLFW comes from
  Homebrew (`brew install glfw`) or from `GLFW_PREFIX`.
- PostScript/EPS curves (`ps_overlay.f90`, `ps_curves.f90`) open stand-alone (`MAGVIEWER.exe curves.ps`) or over a
  layout (`--ps FILE [--ps-offset D]`). `--headless` and `--info` run without a window. Test: `test_ps_offset.exe`.
- The design write-up, including the macOS/Radeon port, is in `docs/magviewer/ch_magviewer.tex`.

## Reference checks on macOS

KLayout is not installed on the Mac. Use `gdstk` from `/Users/skoranne/opt/anaconda3/bin/python3`
as the independent GDSII/OASIS reader; it fails under `python -I` and from other Pythons. The repo's
sample `.oas`/`.gds` files are Git LFS pointers, not real layouts.

## Linux build, run and test notes

### Building
- MAGPARSER (from `src/`, x86_64/Intel host): `bash -lc 'source ~/LOAD_IFX.sh && cd src && make -f Makefile.ifx all'`
  (`DEBUG=1` for a debug build). This overwrites `src/MAGPARSER.exe`, which on rhel8-A is deliberately a DEBUG
  build, so build out of tree there. `all` does not build MAGVIEWER; ask for `MAGVIEWER.exe` explicitly.
  On the aarch64 DGX/GB10 host use `make -f Makefile.nvf all` with the NVIDIA HPC SDK on PATH.
- Out-of-tree build (rhel8-A, or an A/B run against HEAD): the makefiles build in place, so build a copy of the
  tracked sources. Working tree: `git ls-files src | rsync -a --files-from=- . <dir>/`; baseline:
  `git archive HEAD src | tar -x -C <base>/`. In `<dir>/src` repeat `make -k -j24 -f Makefile.ifx MAGPARSER.exe` a
  few times, then run it once serially. Outside a git checkout the version string is `unknown`.
  - `regress.py --bin-dir <dir>/src` selects the executable of the `ctr`, `exe` and `oasis` cases only. The `cmd`
    cases run scripts with their defaults (`src/MAGPARSER.exe`, `src/TRAPFIG.exe`, `src/db/db_*`). Add
    `--env MAGPARSER_EXE=<dir>/src/MAGPARSER.exe` for `multigon`, `dxf_engine`, `persian_*` and `wafer_ilt`, and
    run `run_hier_union.py` and `run_stream_load.py` yourself with the executable as argument.
  - Do not run two `regress.py` runs at the same time: `db_xor_quick` writes into shared files in `src/`.
- C++ layout DB library and tools (`src/db`, its own `Makefile`, g++ C++17 + zlib, nvCOMP auto-detected, `NVCOMP=0`
  disables): `make -C src/db` builds `liblayoutdb.{a,so}` plus the `db_*` tools and `MPW_MERGE`. The Fortran
  makefiles link against these objects, so rebuild `src/db` after changing its sources.
- `src/DEPENDENCIES.txt` must be updated when a Fortran module gains or changes a `use` dependency, or the build
  order breaks. `python3 tools/check_deps.py .` (from `src/`, any host) reports missing edges.

### Checks and CI
- `make -f Makefile.<ifx|nvf|gfortran|mac> check` from `src/` (`src/check.mk`) runs:
  - `check-deps`: `tools/check_deps.py`.
  - `check-hotpath`: `tools/hotpath_audit.py`, the ifx polymorphism / allocatable-copy / false-sharing
    hazards in OpenMP regions. It only warns (`HOTPATH_MIN_SCORE`, default 8).
  - `check-unit`: builds and runs the self-checking tests in `CHECK_UNIT`; logs go to `CHECK_TMP`.
  - `check-db`: `db/regressions/fuzz/run_fuzz.sh` (hostile inputs under ASan/UBSan, `CHECK_FUZZ_ITERS`).
  - `check-review`: every `regress/review/*/run.sh` with `./MAGPARSER.exe`.

  `check-nodata` is the subset that needs neither design data nor a GPU (deps, hotpath, unit, db).
- These targets compile in `src/` with the flags of that `make` call, and `check`/`check-review` link
  `MAGPARSER.exe` again every time (its `db/liblayoutdb.a` prerequisite is FORCE). On rhel8-A pass `DEBUG=1` or
  use an out-of-tree copy. One review suite: `bash regress/review/w9/run.sh /path/to/MAGPARSER.exe` (exit status =
  failures).
- A new self-checking unit test goes into `CHECK_UNIT` in `check.mk` (`CHECK_UNIT_EXTRA` for GPU-only ones).
- CI is `.github/workflows/ci.yml`, manual dispatch only: gfortran build, `check-nodata`, then the review
  regressions. `bash src/tools/ci_local.sh [WORKDIR]` runs the same steps on a Linux host; its exit status is
  the number of failed steps.

### Running and testing
- `MAGPARSER.exe <file.ctr> <max_layers>`: run from `src/`. Layers past `max_layers` are dropped with a
  `WARNING: ... layer(s) not loaded` line, so use 64 for real PDK designs.
- CTR binary operators (dispatched in `src/controlparser.f90` to `BandedRun`): `*` AND (intersection), `+` OR,
  `^` XOR, and three NOT variants: `@` NOT, `~` FRAMENOT, `!` BOOSTNOT (Boost.Polygon). `GROW`, `SIZE` and
  `ASSERT_ZERO` are also available.
  Write self-checking regressions as `exec run t1:nothing = <layer> ASSERT_ZERO t1:nothing` with
  `var abort_on_assert_zero 2`. Level 1 only prints the failure and the run continues. For `^` results,
  `var abort_on_xor 1` does abort.
- Beyond `exec run`, the CTR language has `decl design|hierdesign|celldesign|isodesign|output|memory` and
  some 25 more `exec` commands (`oasout`, `area`, `count`, `measure`, `density`, `drc`, `antenna`, `metalfill`,
  `ebeampec`, `waferwarp`, `xsect`, ...). The `exec` dispatch is one `select case` in `controlparser.f90`
  (search for `'oasout', 'propdump'`); `user_guide.md` documents most of them.
- Main regression harness: `src/regress/regress.py run [--tier quick|full|large] [--only SUBSTR] [--modes gpu,cpu,check]`
  and `regress.py compare BASE.json NEW.json`. It sets `MAGPARSER_LAYER_DIGEST=1`, which prints an order-independent
  digest `(n, area, hsum, hxor)` per output layer. GPU and CPU modes must agree. The exit status is the number of
  failures. To run a single case, use `--only <substring>`. On ifx (CPU-only) builds pass `--modes cpu`.
- Acceptance gate for algorithmic changes: `src/regress/stress/accept.sh [quick|full|rot400|large|all] [exe] [outdir]`,
  which checks the `RELATIONS.md` identities. `quick` must pass first. Single case:
  `python3 src/regress/stress/stress_suite.py run --tier quick --only NAME` (`list` shows the names).
- Topic-specific regressions each have their own README with run instructions:
  - `Regressions/`: Boolean ops on nvf.
  - `src/db/regressions/` (its `README.md` is the index): `xor_regression.sh --quick` for DB R/W/R + KLayout XOR,
    plus OASIS/GDS frontend CTRs, `hier_load/`, `nvdla_seq/`, `fascl/`, `defcheck/`, `hierbool/`, `hiertopo/`,
    `defpdn/`, `multibeam/` (the multibeam writer; KLayout, numpy, scipy), `lvs_loop/` (DEF -> OASIS -> DEF ->
    Verilog netlist loop) and `build_switch/` (`make -C db` compiles again after a configuration change).
  - `src/regress/anyangle/`: `TRAPMERGE.exe` any-angle merge checked against KLayout.
  - `src/regress/rotation/`.
  - `src/regress/dxf/run_dxf_regression.sh` (DXF reader, `--no-klayout` to skip KLayout) and
    `src/regress/curvi/run_persian.sh --quick` (curvilinear designs through DXF and OASIS).
  - `src/db/regressions/nurbs/run_nurbs_regression.sh [exe] [workdir]`: NURBS/curvilinear primitives.
  - `src/regress/waferwarp/run_waferwarp.py`: `exec waferwarp` against closed forms; needs a NASTRAN MODERN
    executable (`--nastran`) and takes about 10 minutes.
  - Self-contained scripts taking `[MAGPARSER.exe]`: `src/regress/hier_union/run_hier_union.py` (hierarchical vs
    `--flat` vs pixel count) and `src/regress/stream_load/run_stream_load.py` (streamed OASIS load routes). Run them
    after changing hierarchical results or the OASIS loader.
  - Curvilinear: `src/regress/multigon/` (OASIS MULTIGON record 35), `src/regress/morph_band_xor/` (GROW/SHRINK
    band identity; keeps TRS off on purpose), `src/regress/wafer_ilt/` (`decl isodesign` / `exec isoout`).
  - `src/regress/metalfill/run_metalfill_regression.sh [exe] [workdir]`: `exec metalfill`.
  - Benchmarks, not pass/fail gates: `src/regress/davinci_cmp/`, `src/regress/beol_reticle_800mm2/`.
  - The other `src/regress/<area>/` directories (`antenna`, `drc`, `ebeampec`, `ebeam_*`, `metalens_fdtd`,
    `pic`, `tsv_hbm`, `keyhole`, `cmp_density`, `dxf_lake`) each hold a `run_*` script, most with a README.
    `perf/p2` and `perf/p3` are the regressions of the performance passes (`run.sh`); `perf/p5`, `gpu_study/`,
    `viewer/` and `sky130/` hold benchmark scripts and decks, not gates.
- Validation means KLayout ground truth: XOR = 0 and matching area against the KLayout Python scripts that sit
  next to each regression.

### Docs worth reading for specific areas
- `user_guide.md`: CTR syntax, MAGPARSER and MAGVIEWER usage.
- `KLAYOUT_OPERATIONS.md`: how KLayout DRC layer operations map to the CTR parser.
- `src/FASCL.md`: per-polygon properties.
- `src/db/README.md`: the DB library and its tools.
- `trs/README.md`: term rewriting.
- `MAGPARSER_USER_GUIDE.tex` and `ANYANGLE_ENGINE_GUIDE.tex` (repo root, PDFs committed) only `\input` chapters:
  `docs/userguide/`, `docs/anyangle/`, `docs/magviewer/`, `docs/datalake/`. Edit the chapters, and run LaTeX from
  the repo root, since the `\input` paths are relative to it.
- `ANYANGLE_ENGINE_GUIDE.tex`: the any-angle engine; its chapter `docs/datalake/ch_def_oasis_datalake.tex`
  covers the LEF/DEF data lake and the net cross-check (`db_netxcheck`, `CONNECT`, `MAGVIEWER --errors`).
- `src/db/DEF_OASIS_SCHEMA.md`: the DEF2OASIS data-lake schema.
- `src/db/DXF_OASIS_SCHEMA.md`: the lossless DXF <-> OASIS data lake (`db_dxf2oasis`, `db_oasis2dxf`).
- `src/ANYANGLE_PLAN.md`, `src/TRAP_DEDUP.md`, `src/COMPRESSED_GEOMETRY.md`: trapezoid engine, trapezoid dedup
  store, and computing directly on compressed geometry.
- `HPLAN.md` and `docs/hierarchical/`: the hierarchical execution plan (stages up to H11) and its write-up.
- `docs/ebeam/README.md`, `docs/ebeam/VIRTUAL_WRITER.md`: e-beam proximity-effect correction (`exec ebeampec`)
  and the virtual multibeam mask writer.
- `docs/perf/README.md`, `src/MEMORY_PERFORMANCE_IMPROVEMENT.txt`: performance passes and the scanline
  event-memory scaling issue.
- `docs/REVIEW_2026-12.md`: the December 2026 engine review, with per-item resolutions in `docs/review/`. Its
  regressions are `src/regress/review/w1` to `w5`; `w6` to `w9` were added later.
- `docs/rc_extraction/` (RC extraction plan and status), `docs/pic/` (photonics flow and router),
  `docs/metalens/`, `docs/antenna/`: design notes of those flows.
- `cluster/mp/README.md`: running CTRs across machines (Julia coordinator, `MAGPARSER.exe --rpc-serve` workers,
  `CLW1` wire format). `src/compact_wire.f90` and `cluster/mp/CompactWire.jl` must stay bit-identical.
  The rest of `cluster/` is the earlier dummy-worker prototype.

## Projects outside `src/`

- `components/`: Fortran 2018 modules (sparse/Krylov, FEM, electrostatics, 2D FDTD, exact polygon predicates) that
  do not depend on MAGPARSER. From `components/`: `make FC=gfortran check` (`FC=ifx`, `DEBUG=1`, `OMP=0`). Its
  `README.md` has the rules a module must follow (no printing or stopping in library code, status codes,
  `class(...)` only at the operator level, tests against closed forms).
- `julia/`: `MagPhotonics` (photonic PCells, GDS/OASIS output through `src/db/pic_api.h`) and `MagFDTD`. From
  `julia/`: `julia --project=. -e 'using Pkg; Pkg.test("MagPhotonics"); Pkg.test("MagFDTD")'`. The C library it
  loads is `src/libmagpic.so` (`make -f Makefile.nvf libmagpic.so`), else `src/db/liblayoutdb.so`; see
  `julia/README.md`.
- `lean/`, `trs/` and `cluster/` are described in `AGENTS.md` and above.
