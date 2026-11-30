# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

The full agent guide (toolchains, code map, gotchas) is maintained in `AGENTS.md` and imported here, so edit that file
rather than duplicating its content:

@AGENTS.md

## Additions not covered in AGENTS.md

### Building
- MAGPARSER (from `src/`, x86_64/Intel host): `bash -lc 'source ~/LOAD_IFX.sh && cd src && make -f Makefile.ifx all'`
  (`DEBUG=1` for a debug build). On the aarch64 DGX/GB10 host use `make -f Makefile.nvf all` with the NVIDIA HPC SDK on PATH.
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
  `var abort_on_assert_zero 1`.
- Main regression harness: `src/regress/regress.py run [--tier quick|full|large] [--only SUBSTR] [--modes gpu,cpu,check]`
  and `regress.py compare BASE.json NEW.json`. It sets `MAGPARSER_LAYER_DIGEST=1`, which prints an order-independent
  digest `(n, area, hsum, hxor)` per output layer. GPU and CPU modes must agree. The exit status is the number of
  failures. To run a single case, use `--only <substring>`.
- Topic-specific regressions each have their own README with run instructions:
  - `Regressions/`: Boolean ops on nvf.
  - `src/db/regressions/`: `xor_regression.sh --quick` for DB R/W/R + KLayout XOR, plus OASIS/GDS frontend CTRs,
    `hier_load/`, `nvdla_seq/`, `fascl/` and `defcheck/`.
  - `src/regress/anyangle/`: `TRAPMERGE.exe` any-angle merge checked against KLayout.
  - `src/regress/rotation/`.
- Validation means KLayout ground truth: XOR = 0 and matching area against the KLayout Python scripts that sit
  next to each regression.

### Docs worth reading for specific areas
- `user_guide.md`: the MAGVIEWER viewer.
- `KLAYOUT_OPERATIONS.md`: how KLayout DRC layer operations map to the CTR parser.
- `src/FASCL.md`: per-polygon properties.
- `src/db/README.md`: the DB library and its tools.
- `trs/README.md`: term rewriting.
- `ANYANGLE_ENGINE_GUIDE.tex`: the any-angle engine.
