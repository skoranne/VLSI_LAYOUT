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

Large DEFs (tiled_35m: 35.7M components, 35.6M nets, 7.2 GB of text, 678 MB gz):
- `db_def2oasis` scans the DEF several times instead of holding it (unless `--rewrite-def`,
  `--check-connectivity` or `DEF2OASIS_INMEM=1` is given): 530 s, 11.6 GB peak, 1.19 GB OASIS
  (CBLOCK + strict). In memory the same conversion needs about 70 GB. `DEF2OASIS_MEM=1` prints the
  resident size per stage.
- MAGPARSER loads that lake in under a minute and runs eight Booleans on the two 35M-box wire
  layers in 83 s, 15 GB peak: `decl design lk = lake.oas`, layers `lk:L68_D20` (met1), `lk:L69_D20`
  (met2), `lk:L67_D20` (li1 rails). It flattens the design cell only (the file's `S_TOP_CELL`),
  not the unplaced `<macro>$LEF` abstracts. The eight areas equal, to the last unit, a scanline
  reference computed straight from the DEF text (2026-12-21), and KLayout on two slices; a
  KLayout merge of the whole design stalls where the design stacks thousands of identical wires.
- Without `--cells` the placed masters are empty, so the design is geometry-flat and the
  hierarchical operations fall back to the flat path by themselves (an `INFO` line says so).
- Set `var netxcheck 0` before `CONNECT` on a lake of this size: the automatic property
  cross-check (and `db_netxcheck`, `db_oasis2def`) reads every property and needs about 9 GB per
  million components + nets. Check those on a slice of the DEF.
- `db_def2oasis` prints a `DEF content:` summary and warns when the DEF is not a routed design.
  `tiled_35m_60util_wxw_monolithic_filled.def.gz` is such a proxy (2026-12-21): none of its
  35,644,130 nets has a pin connection; every net is one horizontal met1 wire plus a met2 piece,
  35,600,773 of which have zero length; there is no via; the supply is 2 x 1,030 li1 stripes
  0.48 um wide at 27.2 um pitch for 10,295 rows (a row-following supply needs 10,296 met1 rails,
  and `sky130hd.pdn.tcl` adds met4 / met5 straps with via stacks). The routes come from
  `bsc_julia/scripts/wxw_partition_route.py` (neighbouring cells joined, no vias written); the
  lake reproduces the DEF exactly.
- Lakes written before schema 3 (db_def2oasis 2.0) lose zero-length wires `( x y ) ( x y )` and
  are rejected by KLayout ("Invalid point list: length is zero"): convert again.

Notes:
- `--cblock-mb 0` disables CBLOCK compression; default is 4 (MiB). `--no-strict` disables STRICT table mode. Both increase file size a lot (plain+no-strict can be ~10GB vs ~250MB cblock+strict for a 35M-instance design).
- Inspect/validate: `./db/db_oasinfo <file.oas>`; extent: `./db/db_extent <file.oas>`.
- If reader reports `CBLOCK comp-type 1 (only 0 = DEFLATE is defined)`: the file used non-conforming comp-type 1 (OASIS spec defines 0=DEFLATE). Our writer emits comp-type 0 (`oasis_writer.cpp:259`); reader accepts 0 (`oasis_parser.hpp:669`). Treat as writer/producer mismatch.
- If reader reports `unknown OASIS record 160 ...`: invalid/corrupt OASIS stream (writer bug or corrupted output).
- Provide `--cells lib.gds/.oas` when real std-cell masters are needed; without it masters become empty LEF-abstract cells (warnings).
