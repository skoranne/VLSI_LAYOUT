# Multibeam E-Beam Mask Writer (MAGPARSER db tool)

## Tool
`src/db/db_multibeam_writer.cpp` (`db_multibeam_writer`)

Input: single-layer mask OASIS/GDS (flat stream via `ldb_stream_boxes`, fallback `ldb_iterate_boxes_flat`).
Output: shot CSV, report, shot-map text dump (`*.shots.oasis.txt`).

## Flow
1. Load layer shapes (bbox + rectangles/polygons as boxes).
2. Rasterize to pixel grid (`pixel_nm`, dbu units).
3. 2-Gaussian PSF proximity/fog model (separable convolution):
   - short-range sigma (`sigma_short_nm`, forward scattering)
   - long-range sigma (`fog_sigma_um`, backscatter/fog/afterglow)
   - eta backscatter ratio
4. Dose correction: `dose = target * pattern / max(eps, exposure)` with fog subtraction term.
5. Dose quantization: linear DAC levels (`dac_bits`).
6. Fracture/schedule: pixel shots, frame assignment by `field_um` FOV, serpentine/meander ordering.
7. Time estimate: `time = total_charge / (current_nA*beams)`; also reports days.

## CLI
```bash
./db_multibeam_writer in.oas out.oas \
  [layer=L[/D]] [pixel_nm=20] [field_um=200] [dac_bits=16] \
  [beams=256] [current_nA=1.0] [dwell_ns=100] [dose_uC_cm2=100] \
  [fog_sigma_um=10] [eta=0.5] [passes=1] [mode=meander|raster]
```

## Report fields
- bbox/input rects/grid
- pixel/field/DAC/beams/passes/mode
- PSF sigmas, eta, dose min/max/target
- shots, frames
- total charge, beam current total, estimated time (s/days)
- fog correction, schedule, quantization
- shots CSV path

## GEANT4/G4CMP confirmation
`src/tsv/` GEANT4+G4CMP integration (arXiv:1403.4984v1; https://github.com/G4CMP/G4CMP.git) used for electron/phonon transport confirmation.

Demo (`/tmp/ebeam_g4cmp_sim.cpp`): 5 keV e- into PMMA/SiO2/Si stack, G4CMP Si lattice attached; records resist/substrate energy deposition and phonon boundary activity.

Evidence images:
- `/tmp/1_original_mask.png`
- `/tmp/2_mask_plus_fill.png`
- `/tmp/3_ebeam_shots_dose.png`
- `/tmp/4_post_geant4_g4cmp_sim.png`

## Build
```bash
cd src/db
g++ -O2 -std=c++17 -Wall -Wextra -I. -DLAYOUTDB_USE_ZLIB -fPIC \
  db_multibeam_writer.cpp liblayoutdb.a -lz -lpthread -lnvcomp -lcudart -o db_multibeam_writer
```
