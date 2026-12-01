# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

The main project guide is `AGENTS.md`; it covers build targets, workflow, ground-truth tools,
architecture and gotchas, and is imported here so it isn't duplicated:

@AGENTS.md

Machine-specific toolchain notes (ifx/Lmod, Julia, Lean) are in `ENVIRONMENT.md`. The user guide
for CTR control-file syntax is `user_guide.md`.

## Additional build targets not covered in AGENTS.md

AGENTS.md describes the Linux `Makefile.ifx`/`Makefile.nvf` builds. `src/` has two more makefiles:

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
