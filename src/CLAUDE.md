# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Scope: `src/`, the MAGPARSER engine and the `db/` layout library. Repo-wide notes (toolchains, KLayout
ground truth, module map, the ifx `class(...)`/OpenMP performance hazard) are in `../AGENTS.md` and
`../ENVIRONMENT.md`. This file adds only what those don't cover.

## Build

Run from `src/`. Pick the makefile for the host: `Makefile.ifx` on x86_64 Linux, `Makefile.nvf` on
aarch64 / DGX Spark, `Makefile.mac` on macOS (see `../CLAUDE.md`). The examples below are for the ifx host.

```sh
bash -lc 'source ~/LOAD_IFX.sh && cd ~/GITHUB/VLSI_LAYOUT/src && make -f Makefile.ifx all'      # MAGPARSER.exe
bash -lc 'source ~/LOAD_IFX.sh && cd ~/GITHUB/VLSI_LAYOUT/src && make -f Makefile.ifx test_trapbool.exe'
make -C db all            # liblayoutdb.a/.so and the db_* CLIs (plain g++, no ifx needed)
```

- Makefile.ifx knobs: `DEBUG=1` (-O0, `-check all`), `STRICT=1` (f18 standard plus runtime checks at -O3),
  `PROFILE=1`, `COVERAGE=1`, `USE_HDF5=1` (links through `mpiifx`). Path overrides: `BOOST_DIR`, `GLFW_LIBDIR`,
  `LDLIBS`, `FORTRAN_COMPILER`.
- `db/liblayoutdb.a` is a FORCE dependency, so every MAGPARSER link re-runs `make -C db`.
- `DEPENDENCIES.txt` holds `LIB_OBJS` (everything in `libmagparser.a`) and the module dependency edges. It
  is incomplete, so `make -j` can race on `.mod` order. Either build serially, or loop `make -k -j` and
  finish with a serial `make`. Add an edge whenever a new `use` appears.
- Several `*_impl.f90` files (design, design_boolean, design_topo, design_device, geometry, diskdesign)
  are **submodules** of the module in `design.f90`/`geometry.f90`. Interfaces are declared in the parent;
  changing a signature means editing both.
- `src/MAGPARSER.exe` on this machine is kept as a DEBUG build on purpose. To test changes without
  replacing it, use the out-of-tree build in `../CLAUDE.md` ("Building").

## Running

```sh
./MAGPARSER.exe file.ctr 64          # 2nd arg = max_layers (layers beyond it are dropped with a WARNING)
./run_magparser.sh file.ctr 64       # same, with OMP_PROC_BIND/OMP_PLACES/thread count set per platform
./MAGPARSER.exe --rpc-serve <addr>   # RPC server mode (rpc_server.f90; MAGPARSER_RPC_TOKEN)
```

Debug/behaviour switches are environment variables named `MAGPARSER_*`; list them with
`/usr/bin/grep -o 'MAGPARSER_[A-Z_]*' *.f90 | sort -u`. The most useful ones:
- `MAGPARSER_LAYER_DIGEST=1`: prints an order-independent digest (n, area, hsum, hxor) of every op's output
  layer. The regression harness relies on it.
- `MAGPARSER_PHASE_TIMERS=1`: wall-clock phase table.
- `MAGPARSER_TRS_RULES`: TRS rewrite rules file.
- `OMP_TARGET_OFFLOAD=MANDATORY|DISABLED`: GPU vs CPU path (nvf builds).

## Tests / regressions

There is no single test runner. Choose by the area you touched:
- **Engine (digest-based, GPU/CPU agreement, A/B):**
  `python3 regress/regress.py run --tier quick --modes cpu --bin-dir . --out OUT [--only NAME]`, then
  `regress.py compare BASE/results.json NEW/results.json`. Exit status = number of failures. Tiers are
  `quick|full|large`. `KNOWN_FAILURES` in `regress.py` lists the cases
  that fail on HEAD (none now).
- **Single CTR:** `./MAGPARSER.exe <ctr> 64`. Self-checking CTRs use `ASSERT_ZERO` / `var abort_on_xor`.
  `abort_on_assert_zero` is a level, not a bool: 2 aborts, 1 only prints.
- **Unit executables:** `make -f Makefile.ifx check-unit` builds and runs the self-checking set (`check.mk`;
  `check-nodata` adds the deps check and db fuzz). Or build one `test_*.exe` target and run it directly.
- **db library:** `bash db/regressions/xor_regression.sh --quick` (R/W/R + KLayout XOR). `db/db_oasis_selftest`.
- **Feature suites (KLayout-verified, exit 0 = pass):** `db/regressions/{fascl,defcheck,hier_load}/run_*_regression.sh
  [MAGPARSER.exe] [workdir]`; also `regress/anyangle/` (gold clips) and `regress/rotation/`. See
  `db/regressions/README.md`.
- **TRS:** `../trs/verify.sh`, `../trs/fortran_vs_julia.py`, and `lake build` in `../lean/`.
- Many CTRs reference designs under `/scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/...` or Git-LFS files.
  `regress.py` holds a `PATH_MAP` for rewriting them. CTRs can use `$VAR` env expansion for portable paths.

## Architecture (the big picture)

**Pipeline:** `mainmagparser.f90` → `ParseControlFile` (`controlparser.f90`, the interpreter). The
CTR is first expanded with m4 if it is a template, then rewritten by the TRS optimizer, then run line by
line in immediate mode:
- `var` sets runtime knobs.
- `decl design|hierdesign|celldesign|isodesign|output|memory NAME = file` loads `.mag`/`.gds`/`.oas` (through
  `layoutdb_loader.f90` → `layoutdb_f_api.f90` → C API `db/layoutdb.h`) or creates scratch databases.
- `exec run dst = a OP b` runs an operation. Layers are named `db:layer`.
- `exec oasout|propdump|propinfo|netinfo|defcheck|tech|area|count|measure|density|drc|antenna|metalfill|...`
  are special commands (one `select case` on the command name, next to `'oasout', 'propdump'`), as are
  `PROPERTY:` statements (FASCL).
- `flush` writes the outputs.

**Operators:**
- Single-character: `+` OR, `*` AND (intersection), `@` NOT, `~` FRAMENOT, `!` Boost NOT, `^` XOR.
- Keywords: `AND` (single-layer, *not* intersection), `GROW`, `SIZE`, `EXTENT`, `OR2/AND2`, `ASSERT_ZERO`,
  the box-level topological selectors (`INTERACT`, `INSIDE`, `COVERS`, ... and `NOT_*` variants).

**Execution paths for one Boolean**, chosen in controlparser:
1. Banded (`band_exec.f90`, `BandedRun`) for large compact layers, which are never fully expanded.
2. Otherwise `LayerExpand`, then a `Calculate*` routine in the design submodules (R-tree/PNum merge in
   `rtree.f90`/`pnummerge.f90`, Boost.Polygon through `boost_polygon_api.cpp`, GPU via OpenMP target
   offload and `gpu_*`/`*.cu`).
3. Any-angle geometry goes through the trapezoid engine (`trap_*.f90`, `exact_predicates.f90`,
   `wide_int.f90`; see `ANYANGLE_PLAN.md`) and NURBS (`nurbs_*`).

**Layer storage:** Boxes live in a `Layer` either expanded (flat box arrays plus an R-tree) or compact
(`compact_layer.f90`, `compressed_spatial_index.f90`, snappy/zstd codecs in `box_codec.f90`/`box_compression.f90`).
Layers spill to `.bin` files in the CTR's `temp_folder` (the `MTL_TEMP_*` directories in `src/` are leftovers
of this). Device residency is tracked in `device_registry.f90`.

**`db/` (C++17):** One core (`layoutdb.cpp`, `gdsii.cpp`, `oasis.cpp`, `oasis_writer.cpp`,
`layoutdb_hier.cpp`, `oasis_tables.cpp`) is linked three ways: into MAGPARSER as `liblayoutdb.a`, into
Julia/others as `liblayoutdb.so`, and into the stand-alone `db_*` CLIs. Shared, record-exact OASIS
encode/decode lives in `oasis_codec.hpp`/`oasis_rec.*`. The OASIS writers default to strict mode with
CBLOCKs. `db/README.md` documents each tool and the writer's encoding decisions.

## Conventions / gotchas

- Fortran sources are free-form `.f90`, preprocessed with `-fpp`. `version_mod.f90` is generated, so
  don't edit it.
- Keep OpenMP hot paths free of polymorphism and of allocatable-component struct copies (see `../AGENTS.md`).
- `src/` is full of untracked outputs (`*.o`, `*.mod`, `*.optrpt`, logs, `.mag`/`.oas`/`.bin`, `MTL_TEMP_*`).
  Don't add them to commits, and don't clean them up wholesale.
- Make each feature/fix on its own git branch. The user is new to git, and `../GIT_CHEAT.md` is their reference.
