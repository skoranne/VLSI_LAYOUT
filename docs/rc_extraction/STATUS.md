# RC Extraction Status (2026-12-13)

## Done (evidence committed)
- LEF stack extraction (Julia, no deps): `src/rc_extract/lef_stack.jl`
  - SKY130: `src/rc_extract/data/sky130_stack.json` (met1-5/li1 + vias; thickness/RPERSQ/CPERSQDIST/EDGECAP).
  - ASAP7: `src/rc_extract/data/asap7_stack.json` (M1-M9/V0-V9/Pad names; this tech LEF lacks thickness/RPERSQ/CPERSQDIST).
- GDS2Mesh + Gmsh: `/tmp/two_lines.gds` -> `/tmp/two_lines_2d.geo` (2 boxes) -> `/tmp/two_lines_2d.msh` (64 nodes, 132 elements). Fixed `src/gds2mesh/src/layoutdb.jl` to prefer `.so` on Linux.
- Julia 2D FDM electrostatic capacitance solver (GPU): `src/rc_extract/fdm_cap2d.jl`
  - CPU SOR: C_energy=0.171437 fF/um, C_gauss=0.175918 fF/um
  - GPU CUDA.jl Jacobi (NVIDIA GB10): C_energy=0.173649 fF/um, C_gauss=0.174950 fF/um
  - Parallel-plate ref 0.047960 fF/um (SKY130 met1-like W=0.5 T=0.35 S=0.5 H=0.36um eps_r=3.9)
- DEF-driven BEOL RC vs OpenROAD SPEF (SKY130 bimc_master): `src/rc_extract/rc_def_spef_check.py`
  - bimc_isync_hfns_L1_1: estC=62.389FF estR=8085.376ohm spefC=48.062FF spefR=305.447ohm (C_ratio=1.298)
  - bimc_ecc_error: estC=6.099FF spefC=5.958FF (C_ratio=1.024)
  - bimc_interrupt: estC=11.735FF spefC=9.538FF (C_ratio=1.230, R_ratio=1.243)
- OASIS-driven BEOL estimate (layoutdb flatten+stream): `src/rc_extract/rc_oasis_beol.py`
  - bimc_master.oas met1 (68): shapes=198143 area_um2=82573.827 perim_um=648539.170 est_plate+fringe_C=28437.910 FF.

## Blockers (user action/access needed)
- `spark-bc08.local`: reachable; SSH host key accepted; auth fails (`Permission denied (publickey,password)`). Need SSH key/password access to run large GPU experiments there.
- GT2N PDK/tech LEF/ITF/stackup path not found on this host.
- OpenROAD binary not in PATH (used existing SPEF reference only). FasterCap not installed. NASTRAN MODERN FEM not available. MueLU AMG GPU (Trilinos) not integrated.
- ASAP7 tech LEF used (`asap7_tech_1x_201209.lef`) lacks thickness/RPERSQ/CPERSQDIST; need RCX/ITF/stackup source.
- Device-structure extraction not implemented (BEOL only). Full per-net 3D field solve / SPEF emission not completed.
