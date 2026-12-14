# RC Extraction (SKY130 / ASAP7 / GT2N) — Plan and Status

## Objective (from request)
Use GEANT4 or a FEM/FDM/FVM code in Julia to perform RC extraction from DEF and OASIS for SKY130, ASAP7, GT2N using PDK stack/dielectrics. Validate vs OpenROAD SPEF RCX and/or FasterCap. Do BEOL first, then device structures. Use NASTRAN MODERN FEM and MueLU AMG GPU sparse solver for compute-intensive parts; run large experiments on `spark-bc08.local`.

## Current assets in repo
- **Layout I/O:** `src/db` (OASIS/GDS/DEF readers), `src/db/julia/LayoutDB`, `src/gds2mesh` (GDS/OASIS → Gmsh `.geo/.msh` via Julia + `ldb` C API).
- **PDK examples (local):**
  - SKY130A: `/scratch1/skoranne/JANESTREET_ASIC/*/tt*/tech/sky130A` (LEF/tech files may exist)
  - ASAP7: `/scratch1/skoranne/PNR_EXPERIMENT/.../asap7*`, `/scratch1/skoranne/juliaxls/sram_compiler_layouts_20261204/asap7`
  - GT2N: not found under `/scratch1/skoranne/OSS_EDA_TOOLS/pdks` (path missing) or obvious dirs (needs location)
- **SPEF references:** examples under `/scratch1/skoranne/PNR_EXPERIMENT/**.spef`, `/scratch1/skoranne/LARGE_DESIGNS/**.spef` (OpenROAD-style SPEF outputs in some flows).
- **Tools present:** Julia 1.13.4; GEANT4+G4CMP installed (used for TSV/ebeam demos); `gmsh` likely needed for mesh; no `openroad`, `fastercap`, `nastran` in PATH on this host.

## Blockers / gaps
- No Julia FEM/FDM/FVM RC solver implemented (electrostatics/field solver + extraction).
- No MueLU/Trilinos GPU AMG solver integration in Julia workflow (would need wrappers/builds).
- NASTRAN MODERN FEM not installed/integrated.
- FasterCap not installed; OpenROAD not found for SPEF RCX runs.
- GT2N PDK path not located; full stack/dielectric tables must be extracted from PDK tech LEF/ITF/process docs.
- `spark-bc08.local` not accessed in this environment (large GPU runs need that host).

## Proposed phased plan
1. **Data ingestion (BEOL):**
   - Parse LEF/DEF (and/or OASIS via `layoutdb`) to get conductor layers, vias, dielectrics (ε_r, thickness) from PDK tech LEF / ITF (OpenROAD `*.tlef`, `*.lef`, `*.setrc`).
   - Map SKY130/ASAP7/GT2N layer names to stack (z-ranges, materials).
2. **Meshing:**
   - Use `src/gds2mesh` to generate 2D/3D meshes from extracted conductor shapes + stack (Gmsh). Validate mesh quality.
3. **Field solve (choose one path):**
   - **Julia FDM/FEM:** implement 3D electrostatic Laplace with Dirichlet/Neumann BCs; assemble sparse SPD; solve with GPU AMG (e.g. `AlgebraicMultigrid.jl` / custom MueLU via Cxx/ccall) for capacitance extraction per net/coupling.
   - **GEANT4:** not a field solver for steady RC; better for particle/energy transport (not primary for capacitance extraction). Use only if coupled physics required.
4. **Extraction + validation:**
   - Compute capacitances (ground + coupling) per net; emit SPEF (or compare fields) vs OpenROAD RCX output (`rcx`, `write_spef`) and/or FasterCap on selected structures.
5. **Device structures (after BEOL):** extend to MOSFET/WELL/implant regions using PDK device definitions.
6. **Compute/GPU + remote runs:** move solver + large meshes to `spark-bc08.local`; integrate MueLU AMG GPU (Trilinos) or Julia GPU solvers.

## Immediate next steps (actionable)
- Inventory PDK tech files for SKY130A, ASAP7, GT2N (dielectric ε_r, thickness, conductivity where relevant).
- Add a Julia script to extract layer stack from LEF/tech (`src/db`/parsers or external). Output YAML/JSON stack.
- Run `gds2mesh` examples on a small BEOL test case; document mesh → solver pipeline.
- Prototype 2D capacitance (stripline/crossing) in Julia with a GPU sparse solve; compare to analytical/FasterCap.
