# AGENTS.md

Guidance for agentic work in this VLSI layout research repository (Fortran 90 + C/C++/CUDA, OpenMP/GPU offload). More src-engine detail: `src/CLAUDE.md`; env: `ENVIRONMENT.md`; db tools: `src/db/README.md`.

## Build (run from `src/`)
- No root `Makefile`. Use toolchain-specific makefiles in `src/`:
  - `Makefile.ifx` (x86_64/Intel): `ifx`/`h5fc`/`mpiifx`; CPU stubs for `.cu` files (g++). `DEBUG=1`, `STRICT=1`, `PROFILE=1`, `COVERAGE=1`, `USE_HDF5=1` optional.
  - `Makefile.nvf` (non-x86_64/NVIDIA HPC SDK): `nvfortran`+`nvcc`; GPU/OpenMP offload (`GPU_CC`, `GPU=0` CPU-only, `APU=1` unified-memory experimental). `box_codec.o` is intentionally built at `-O1` (nvfortran -O3 miscompile).
- Intel toolchain is **not on PATH**. Source in the same shell as `make` (subshell loses env):
  - `bash -lc 'source ~/LOAD_IFX.sh && cd /home/skoranne/GITHUB/VLSI_LAYOUT/src && make -f Makefile.ifx all'`
  - See `ENVIRONMENT.md` for module/load details (`~/modulefiles`, `/scratch1/skoranne/intel/oneapi`).
- Common targets: `all` -> `MAGPARSER.exe`; `unit_test` (builds test_*.exe set; see makefile); `clean` removes `*.o *.mod *.a *.exe` in `src/`.
- Single target/test: `make -f Makefile.ifx test_morton.exe` (or any explicit `*.exe` target). `TRS_OPT.exe` is a small stand-alone target (`trs_main.o` + `trs_optimizer.o`).
- `src/db/liblayoutdb.a` is FORCE-rebuilt via `make -C db` from both makefiles; C++ DB tools are built in `src/db/` (e.g. `make -C db db_defcheck db_netxcheck db_def2oasis db_oasis2def`).
- `src/start_development.sh` defines `bc/bx/bd` helpers and selects makefile by `uname -m`, but hardcodes `BUILD_HOME=/home/skoranne/GITHUB/VLSI_LAYOUT/src`.
- `src/DEPENDENCIES.txt` is included by both makefiles (defines `LIB_OBJS` and Fortran module deps); update it when module deps/`use`s change. It is incomplete, so `make -j` can race on `.mod` order: build serially, or `make -k -j` then a serial `make`.
- Several `*_impl.f90` files (`design*`, `geometry`, `diskdesign`) are Fortran submodules whose interfaces live in `design.f90`/`geometry.f90`; change signature in both parent and impl. `version_mod.f90` is generated.

## Run / workflow
- Main driver: `./MAGPARSER.exe <file.ctr> [max_layers]` (run from `src/`; second arg needed for designs with many layers, e.g. 64). `--rpc-serve <addr>` for RPC mode.
- `src/runmag.sh` runs `$INSTALL_PATH/bin/MAGPARSER.exe` (top-level `bin/`, not `src/`) with fixed OMP env; `src/run_magparser.sh` is the fuller platform-aware runner. Both hardcode paths.
- `.ctr` files are MAGPARSER control scripts (`src/*.ctr`, `examples/`). Some are `m4` templates (`include('.../src/op_template.m4')`, macros like `RUN_LOOP`/`OP1`); expand with `m4` before running when using template form. CTRs may use `$VAR` env expansion.
- Useful runtime env vars: `MAGPARSER_LAYER_DIGEST=1` (order-independent op digest; used by regressions), `MAGPARSER_PHASE_TIMERS=1`, `MAGPARSER_TRS_RULES`, `OMP_TARGET_OFFLOAD=MANDATORY|DISABLED` (nvf). `abort_on_assert_zero` is a level (2 aborts, 1 prints).
- `.mag` = Magic layout I/O; `.bin` = intermediate/binary layer data. Conversion helpers in `src/` (`gds2bin`, `bin2gds`, `binall2gds`, `kconvert`, `createmagic`) invoke `klayout` and embed machine-specific paths.
- No CI / no single test runner. Validate by building a target and running a focused exe/CTR. Engine regression: `python3 regress/regress.py run --tier quick --modes cpu --bin-dir . --out OUT [--only NAME]` then `regress.py compare BASE NEW` (exit status = failures; known HEAD failures exist). Feature regressions: `src/db/regressions/{fascl,defcheck,hier_load}/run_*_regression.sh`, `db/regressions/xor_regression.sh --quick`.

## Ground-truth validation (KLayout)
- KLayout 0.30.3 (`/scratch1/skoranne/OSS_EDA_TOOLS/klayout-0.30.3/bin-release/klayout`, `HAVE_PYTHON=1 HAVE_RUBY=0`): **Python macros only**. Needs `LD_LIBRARY_PATH` set to include the klayout release dir + `/usr/local/lib64` + Intel oneAPI (`mpi/libfabric/lib`, `mpi/lib`, `umf/lib`, `compiler/*/lib`) + conda env lib (e.g. `/scratch1/skoranne/CAD/CONDA/envs/idp/lib`). Run: `klayout -b -r script.py -rd NAME=value` (`import pya`; `-rd` values become globals).
- System `/usr/bin/klayout` (0.27.8) runs Ruby only via `RBA::` namespace (`RBA::Layout.new`, not bare `Layout`); `strmxor`/`strmcmp` live in `/usr/bin`. `src/db/regressions/mpw_merge_check.rb` targets this.

## Architecture (high-signal map)
- Fortran core (`src/`): parse/control (`mainmagparser.f90`, `magparser.f90`, `controlparser.f90`), geometry/design (`geometry*.f90`, `design*.f90`, `datastructures.f90`), spatial/ops (`rtree.f90`, `morton.f90`, `pnummerge.f90`, `RLEMerge.f90`, `interaction.f90`, `contour.f90`, `polygon_fracture.f90`, `box*`), I/O (`hdfdata.f90`, `kldata.f90`, `serialization.f90`, `boxbytestream.f90`).
- Native/GPU: `gpu_morton*.{cu,f90}`, `event_sorter*.{cu,f90}`, `pnum_cc_gpu.cu`, `box_not_gpu.cu`, `nurbs_gpu/*`, `boost_polygon_api.*`, `snappy_api.cpp`, `omp_target_stubs.c` (ifx link).
- `src/db/`: C/C++ GDSII+OASIS reader/writer library (Fortran/Julia-callable API, mmap I/O, lazy OASIS repetition expansion, optional nvCOMP CBLOCK). Requirements: `src/db/dbplan.txt`; details: `src/db/README.md`.
- DEF/LEF/OASIS flow (`src/db/`): streaming reader `def_reader.hpp`; tools `db_defcheck`, `db_def2oas`, `db_def2oasis`/`db_oasis2def` (lossless, byte-identical round trip, schema `src/db/DEF_OASIS_SCHEMA.md`), `db_netxcheck`. Regressions: `src/db/regressions/defcheck_mkALU.sh`, `def2oas_mkALU.sh`, `def2oas_rt/run_roundtrip.sh [--klayout]`, `defcheck/run_defcheck_regression.sh [exe] [dir] [--scale]`.
- MPW merge (`src/db/MPW_MERGE`): merges per-slot OASIS with scribe lanes/content-hash dedup (`--verify`); KLayout check `src/db/regressions/mpw_merge_check.rb`.
- TRS (CTR compile-time optimizer): Fortran pass `src/trs_optimizer.f90` (`TRSOptimizerModule`, runs after m4 in `ParseControlFile`; `var trs_rules <file|none>`, `MAGPARSER_TRS_RULES`, `var trs_enable 0/1`; stand-alone `TRS_OPT.exe`). Repo-root artifacts: `relations_trs.rules/json`, `trs_dag.jl`, `trs/` (verify/check scripts), `lean/` (`lake build`, Lean via `~/.elan/bin`), `RELATIONS.md`, `RELATIONS_TRS.tex`. Selectors are box-level; CTR `AND` is single-layer, intersection is `*`.
- FASCL / connectivity (MAGPARSER): per-polygon properties (`property_table.f90`, `fascl.f90`; `PROPERTY:NAME = db:layer FASCL ...`; `exec propinfo|propdump`), OASIS out (`prop_oasis.f90` + `db/prop_oasis_writer.cpp`; `exec oasout`), connect/nets (`fascl_connect.f90`; `CONNECT ...` / `CONNECT STACK <tech> <db> [lo hi]`; `NET_ID`/`exec netinfo`), built-in tech stacks `tech_stacks.f90` (SKY130, ASAP7, GT2N, GT2N_BS, GT2N_FULL; PDK maps under `/scratch1/skoranne/OSS_EDA_TOOLS/pdks/{asap7,GT2N}`), DEF cross-check (`exec defcheck ...`; `db/def_probe.cpp`). Regressions: `src/db/regressions/fascl/run_fascl_regression.sh`.

## Gotchas
- Many scripts/makefiles hardcode machine paths (`/scratch1/skoranne/...`, `/home/skoranne/...`, Boost/HDF5/GLFW/lib dirs). Verify/override vars (`BOOST_DIR`, `GLFW_LIBDIR`, `HDF5_FC`, `LDFLAGS/LDLIBS`, etc.) instead of assuming portability.
- `src/` contains generated artifacts and ad-hoc logs/binaries (`*.o *.mod *.exe *.ctr *.mag *.bin` etc.); do not blanket-delete. Never commit generated layout/DRC artifacts (DEF/SPEF/ODB/reports/routed outputs); keep ignored / `git rm --cached` if tracked.
- ifx vs nvf builds differ in preprocessing/CUDA/offload handling and linked objects; use the matching makefile.
- **Intel ifx `class(...)` hazard (hot paths):** avoid `class(...)` dummies, type-bound procedures on concrete derived types with allocatable components, and allocatable-component derived-type copies in OpenMP hot loops. `ifx` emits global RTTI/descriptor writes causing cache-line ping-pong (seen as severe CPU slowdowns; fixed in commits like `55b8c2f`/`7138cb2`). Prefer `type(...)`/POD/no-allocatable-component hot structs on all branches.
- Prebuilt binaries exist in top-level `bin/`; `runmag.sh` uses them. Rebuilding in `src/` does not update `bin/` unless copied. `src/MAGPARSER.exe` on this machine is intentionally kept as a DEBUG build; avoid overwriting it casually (build/test out-of-tree or copy deliberately).
- Make each feature/fix on its own git branch.
