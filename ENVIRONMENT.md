# ENVIRONMENT.md: local toolchain notes

## Intel Fortran (ifx), used by `src/Makefile.ifx`

```bash
source /home/skoranne/LOAD_IFX.sh     # loads: tbb compiler-rt umf mpi compiler-intel-llvm/latest
which ifx                             # /scratch1/skoranne/intel/oneapi/compiler/2025.0/bin/ifx
ifx --version                         # ifx (IFX) 2025.0.0 20241008
```

- The modulefiles live in `~/modulefiles` (on `MODULEPATH` in a login shell); the oneAPI install is
  `/scratch1/skoranne/intel/oneapi` (`setvars.sh` there is an alternative way to load it).
- `compiler-intel-llvm/latest` requires `tbb` to be loaded first, so load the modules in the order the script uses.
- Source the script in the same shell that runs the build. `source ... | tail` runs it in a
  subshell and loses the environment. From a non-interactive tool:
  `bash -lc 'source ~/LOAD_IFX.sh && cd src && make -f Makefile.ifx all'`.
- ifx is **not** on PATH by default; `gfortran` (`/usr/bin`) and `h5fc` are.

## Other tools
- Julia: `~/.juliaup/bin/julia` (runs `trs_dag.jl`).
- Lean 4.36.0 via elan: `~/.elan/bin` (not on PATH by default); proofs in `lean/`.

## SkyWater 130 (SKY130HD) DEF/LEF -> OASIS (db_def2oasis, spark)

Tech/cell LEFs (OpenROAD test install on spark):
- Tech: `/home/skoranne/OpenROAD/test/sky130hd/sky130hd.tlef`
- Std cells (merged): `/home/skoranne/OpenROAD/test/sky130hd/sky130_fd_sc_hd_merged.lef`
  (alternatives: `sky130hd_std_cell.lef`, `sky130_fd_sc_hd.lef` in same dir)

Convert a filled DEF (.def or .def.gz) to OASIS:
```bash
cd /home/skoranne/GITHUB/VLSI_LAYOUT/src
# Plain OASIS (no CBLOCK, no strict) — largest, most compatible:
./db/db_def2oasis ~/design_filled.def.gz ~/design_plain.oas \
  --lef /home/skoranne/OpenROAD/test/sky130hd/sky130hd.tlef \
  --lef /home/skoranne/OpenROAD/test/sky130hd/sky130_fd_sc_hd_merged.lef \
  --cblock-mb 0 --no-strict

# Default (CBLOCK 4MB + strict) — smallest, preferred:
./db/db_def2oasis ~/design_filled.def.gz ~/design.oas \
  --lef /home/skoranne/OpenROAD/test/sky130hd/sky130hd.tlef \
  --lef /home/skoranne/OpenROAD/test/sky130hd/sky130_fd_sc_hd_merged.lef

# CBLOCK but not strict:
./db/db_def2oasis ... --no-strict
```

Notes:
- `--cblock-mb 0` disables CBLOCK compression; default is 4 (MiB). `--no-strict` disables STRICT table mode. Both increase file size a lot (plain+no-strict can be ~10GB vs ~250MB cblock+strict for a 35M-instance design).
- Inspect/validate: `./db/db_oasinfo <file.oas>`; extent: `./db/db_extent <file.oas>`.
- If reader reports `CBLOCK comp-type 1 (only 0 = DEFLATE is defined)`: the file used non-conforming comp-type 1 (OASIS spec defines 0=DEFLATE). Our writer emits comp-type 0 (`oasis_writer.cpp:259`); reader accepts 0 (`oasis_parser.hpp:669`). Treat as writer/producer mismatch.
- If reader reports `unknown OASIS record 160 ...`: invalid/corrupt OASIS stream (writer bug or corrupted output).
- Provide `--cells lib.gds/.oas` when real std-cell masters are needed; without it masters become empty LEF-abstract cells (warnings).
