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
- MAGPARSER loaded the first lake (the DEF as delivered, li1 stripes; since deleted) in under a
  minute and ran eight Booleans on the two 35M-box wire
  layers in 83 s, 15 GB peak: `decl design lk = lake.oas`, layers `lk:L68_D20` (met1), `lk:L69_D20`
  (met2), `lk:L67_D20` (li1 rails). It flattens the design cell only (the file's `S_TOP_CELL`),
  not the unplaced `<macro>$LEF` abstracts. The eight areas equal, to the last unit, a scanline
  reference computed straight from the DEF text (2026-12-21), and KLayout on two slices; a
  KLayout merge of the whole design stalls where the design stacks thousands of identical wires.
- Without `--cells` and without vias the placed masters are empty, so the design is geometry-flat
  and the hierarchical operations fall back to the flat path by themselves (an `INFO` line says so).
- Set `var netxcheck 0` before `CONNECT` on a lake of this size: the automatic property
  cross-check (and `db_netxcheck`, `db_oasis2def`) reads every property and needs about 9 GB per
  million components + nets. Check those on a slice of the DEF.
- `db_def2oasis` prints a `DEF content:` summary and warns when the DEF is not a routed design.
  The DEF as delivered, `tiled_35m_60util_wxw_monolithic_filled.def.gz`, was such a proxy
  (2026-12-21; deleted the same day with its lake `tiled_35m_lake.oas`, replaced by the `_pdn`
  files below, which keep its components, rows and nets unchanged): none of its
  35,644,130 nets has a pin connection; every net is one horizontal met1 wire plus a met2 piece,
  35,600,773 of which have zero length; no net has a via; the supply was 2 x 1,030 li1 stripes
  0.48 um wide at 27.2 um pitch for 10,295 rows, with power drawn over the ground pins (VPWR at
  y = 0 under an N row). The routes come from `bsc_julia/scripts/wxw_partition_route.py`
  (neighbouring cells joined, no vias written); `compact_csr_flat_flow.jl` only counts a PG mesh
  and never calls `PhysicalImplementation.build_pg_mesh`. The lake reproduces the DEF exactly.
- `db_defpdn in.def.gz out.def.gz --arrays` puts pdngen's SKY130HD grid into such a DEF (86 s,
  87 MB): `~/tiled_35m_60util_wxw_monolithic_pdn.def.gz` has 10,296 met1 rails, 2,063 met4 and
  2,059 met5 straps, 10,620,324 rail-to-met4 via stacks and 2,123,859 via4, as 14,426 statements;
  its lake is `~/tiled_35m_pdn_lake.oas` (1.19 GB, 540 s, 11.6 GB peak; `--verify-strict` OK,
  KLayout reads it). MAGPARSER `--flat`, one layer per run (only the layers a CTR names are
  loaded; about 16 GB and 2 min each): the merged areas of met1..met5 and via..via4 equal a
  scanline reference from the DEF text to the last unit, `via4 NOT met4` and `via4 NOT met5` are
  empty. The vias are placed cells, so the default execution is hierarchical on this lake, and
  hierarchical result boxes may overlap (compare by XOR, not by the digest's box-sum area):
  `met4 * met5` hierarchical XOR flat is empty. An operation on the wire layers goes back to the
  flat path by itself (`met1 * met2`: "the top cell itself holds 71298556 of 113779852 operand
  boxes (63%)", area equal to the reference), `via NOT met1` runs hierarchically in 35 s (10.6M
  placements, one evaluation) and is empty; both in one run: 299 s, 18.5 GB. The proxy routes are
  still not a routed design, and with real rails every proxy met1 wire lies inside a rail (met1
  merged = rails + 0.00004%).
- Profiling with Nsight Systems (`/usr/local/cuda/bin/nsys`, 2025.3.2). CPU sampling needs
  `sudo sysctl kernel.perf_event_paranoid=2` (it was 4); then
  `nsys profile -o out --sample=process-tree --backtrace=fp --sampling-period=5616000 --cpuctxsw=none
  --trace=cuda,osrt --osrt-threshold=1000000 -- MAGPARSER.exe deck.ctr 64`, `nsys stats --report
  cuda_gpu_kern_sum --report cuda_api_sum out.sqlite`, and the samples from the SQLite export
  (`COMPOSITE_EVENTS`, `SAMPLING_CALLCHAINS`; nvfortran code unwinds by frame pointer about half the
  time). Runs and reports of 2026-12-21 are in `~/tiled_35m_nsys`: the 1000-relation RELATIONS deck
  (`trs/relations_stress.py gen --tier full --per-ctr 1000`, A = met1, B = met4 of
  `tiled_35m_pdn_lake.oas`, `OMP_TARGET_OFFLOAD=MANDATORY`), 412 s before and 112 s after:
  the hierarchical hook no longer reads the lake again to decline an operation (about -110 s) and
  declines the strap-over-pads operations (about -120 s), one 768 MB CBLOCK is inflated on the CPU
  (18.7 s -> 1.7 s per read), and a GPU NOT with nothing to hand back to the CPU skips its host
  passes (XOR 32 s -> 17 s). All 1000 identities hold and the 5 negative controls fail in both.
  XOR above 500,000 boxes already ran on the GPU NOT kernel (`xor.via_not`); the small ones use
  Boost.Polygon and cost 0.1 s in total. `MAGPARSER_XOR_VIA_NOT=1` / `MAGPARSER_OR_VIA_NOT=1` send
  all of them to the GPU (122 s instead of 112 s), but then the box decomposition of small results
  differs from the CPU build's, which the digest comparison of `regress.py` does not allow.
- JuliaXLS+Physical's own grid (`build_pg_mesh`, `tech/sky130_tech.json`) has the same structure
  as `sky130hd.pdn.tcl` (met1 0.48 rails on every row, met4 vertical, met5 horizontal, via1-3
  stacks at rail x met4, via4 at met4 x met5) but not the same numbers: one strap every 27.6 /
  27.2 um with the nets alternating (55.2 / 54.4 um per net; pdngen 27.14 / 27.2 um per net), met5
  3.2 um wide (pdngen 1.6), offsets 4.6 / 6.8 um (pdngen 13.57 / 13.6), plus a met4 / met5 core
  ring. `write_pg_def` alone writes the straps as `+ RECT` and only the via4, not the stacks.
- Lakes written before schema 3 (db_def2oasis 2.0) lose zero-length wires `( x y ) ( x y )` and
  are rejected by KLayout ("Invalid point list: length is zero"): convert again.

Notes:
- `--cblock-mb 0` disables CBLOCK compression; default is 4 (MiB). `--no-strict` disables STRICT table mode. Both increase file size a lot (plain+no-strict can be ~10GB vs ~250MB cblock+strict for a 35M-instance design).
- Inspect/validate: `./db/db_oasinfo <file.oas>`; extent: `./db/db_extent <file.oas>`.
- If reader reports `CBLOCK comp-type 1 (only 0 = DEFLATE is defined)`: the file used non-conforming comp-type 1 (OASIS spec defines 0=DEFLATE). Our writer emits comp-type 0 (`oasis_writer.cpp:259`); reader accepts 0 (`oasis_parser.hpp:669`). Treat as writer/producer mismatch.
- If reader reports `unknown OASIS record 160 ...`: invalid/corrupt OASIS stream (writer bug or corrupted output).
- Provide `--cells lib.gds/.oas` when real std-cell masters are needed; without it masters become empty LEF-abstract cells (warnings).
