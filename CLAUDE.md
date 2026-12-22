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
  It links `db/liblayoutdb.a`, which you build separately with `make` in `src/db/`. `Makefile.mac` does
  **not** relink when that archive changes, so delete `MAGPARSER.exe`/`MAGVIEWER.exe` first.
  Options: `DEBUG=1`, `STRICT=1` (`-stand f18` + runtime checks), `USE_HDF5=1`. Paths you can override:
  `BOOST_DIR`, `SNAPPY_PREFIX` (Intel Python env), `ZSTD_PREFIX`, `GLFW_PREFIX`.
  - The macOS build adds `omp_target_host.o`, because macOS libiomp5 has no `omp_target_*` routines.
    Code guarded by `__APPLE__ && __INTEL_COMPILER` works around ifort crashes, such as the parallel
    `CalculateNOT`.
  - To run MAGPARSER on macOS you need
    `DYLD_LIBRARY_PATH=/opt/intel/oneapi/intelpython/python3.9/envs/2022.2.1/lib:/usr/local/opt/zstd/lib`,
    `ulimit -s 65532` and `OMP_STACKSIZE=1G`. Set that DYLD path only for MAGPARSER: Python and Julia
    segfault with it exported.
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
- C++ layout DB library and tools (`src/db`, its own `Makefile`, g++ C++17 + zlib, nvCOMP auto-detected, `NVCOMP=0`
  disables): `make -C src/db` builds `liblayoutdb.{a,so}` plus the `db_*` tools and `MPW_MERGE`. The Fortran
  makefiles link against these objects, so rebuild `src/db` after changing its sources.
- `src/DEPENDENCIES.txt` must be updated when a Fortran module gains or changes a `use` dependency, or the build
  order breaks.

### Running and testing
- `MAGPARSER.exe <file.ctr> <max_layers>`: run from `src/`. Layers past `max_layers` are dropped with a
  `WARNING: ... layer(s) not loaded` line, so use 64 for real PDK designs.
- CTR binary operators (dispatched in `src/controlparser.f90` to `BandedRun`): `*` AND (intersection), `+` OR,
  `^` XOR, and three NOT variants: `@` NOT, `~` FRAMENOT, `!` BOOSTNOT (Boost.Polygon). `GROW`, `SIZE` and
  `ASSERT_ZERO` are also available.
  Write self-checking regressions as `exec run t1:nothing = <layer> ASSERT_ZERO t1:nothing` with
  `var abort_on_assert_zero 2`. Level 1 only prints the failure and the run continues. For `^` results,
  `var abort_on_xor 1` does abort.
- Main regression harness: `src/regress/regress.py run [--tier quick|full|large] [--only SUBSTR] [--modes gpu,cpu,check]`
  and `regress.py compare BASE.json NEW.json`. It sets `MAGPARSER_LAYER_DIGEST=1`, which prints an order-independent
  digest `(n, area, hsum, hxor)` per output layer. GPU and CPU modes must agree. The exit status is the number of
  failures. To run a single case, use `--only <substring>`. On ifx (CPU-only) builds pass `--modes cpu`.
- Acceptance gate for algorithmic changes: `src/regress/stress/accept.sh [quick|full|rot400|large|all] [exe] [outdir]`,
  which checks the `RELATIONS.md` identities. `quick` must pass first. Single case:
  `python3 src/regress/stress/stress_suite.py run --tier quick --only NAME` (`list` shows the names).
- Topic-specific regressions each have their own README with run instructions:
  - `Regressions/`: Boolean ops on nvf.
  - `src/db/regressions/`: `xor_regression.sh --quick` for DB R/W/R + KLayout XOR, plus OASIS/GDS frontend CTRs,
    `hier_load/`, `nvdla_seq/`, `fascl/` and `defcheck/`.
  - `src/regress/anyangle/`: `TRAPMERGE.exe` any-angle merge checked against KLayout.
  - `src/regress/rotation/`.
  - `src/regress/dxf/run_dxf_regression.sh` (DXF reader, `--no-klayout` to skip KLayout) and
    `src/regress/curvi/run_persian.sh --quick` (curvilinear designs through DXF and OASIS).
  - `src/db/regressions/nurbs/run_nurbs_regression.sh [exe] [workdir]`: NURBS/curvilinear primitives.
  - `src/regress/waferwarp/run_waferwarp.py`: `exec waferwarp` against closed forms; needs a NASTRAN MODERN
    executable (`--nastran`) and takes about 10 minutes.
- Validation means KLayout ground truth: XOR = 0 and matching area against the KLayout Python scripts that sit
  next to each regression.

### Docs worth reading for specific areas
- `user_guide.md`: CTR syntax, MAGPARSER and MAGVIEWER usage.
- `KLAYOUT_OPERATIONS.md`: how KLayout DRC layer operations map to the CTR parser.
- `src/FASCL.md`: per-polygon properties.
- `src/db/README.md`: the DB library and its tools.
- `trs/README.md`: term rewriting.
- `ANYANGLE_ENGINE_GUIDE.tex`: the any-angle engine; its chapter `docs/datalake/ch_def_oasis_datalake.tex`
  covers the LEF/DEF data lake and the net cross-check (`db_netxcheck`, `CONNECT`, `MAGVIEWER --errors`).
- `src/db/DEF_OASIS_SCHEMA.md`: the DEF2OASIS data-lake schema.
- `src/db/DXF_OASIS_SCHEMA.md`: the lossless DXF <-> OASIS data lake (`db_dxf2oasis`, `db_oasis2dxf`).
- `src/ANYANGLE_PLAN.md`, `src/TRAP_DEDUP.md`, `src/COMPRESSED_GEOMETRY.md`: trapezoid engine, trapezoid dedup
  store, and computing directly on compressed geometry.
- `cluster/mp/README.md`: running CTRs across machines (Julia coordinator, `MAGPARSER.exe --rpc-serve` workers,
  `CLW1` wire format). `src/compact_wire.f90` and `cluster/mp/CompactWire.jl` must stay bit-identical.
  The rest of `cluster/` is the earlier dummy-worker prototype.
