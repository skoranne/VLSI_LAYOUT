# CMP Density Check and Metal Fill (SKY130)

## MAGPARSER: `exec density`
```text
exec density <db:layer> [window_um [min [max]]] [step=um] [dbu=um] [extent=x0,y0,x1,y1] [csv=file] [fail=1]
```
- The layer is healed (interior-disjoint boxes). Its exact area is accumulated on a grid of
  `step x step` cells (int64 dbu^2) and every `window x window` window, stepped by `step`, is summed
  from 2-D prefix sums: O(boxes + cells), exact.
- Defaults: window 700 um, step = window, limits 0..1, dbu 0.001 um. `window` must be a multiple of `step`.
- `extent` defaults to the layer bbox (a WARNING is printed); pass the die / prBoundary for sign-off.
  Windows overhanging the extent are clipped and divided by their clipped area.
- Prints `CMP_DENSITY line=.. windows=.. bad=..`, global density, min/max window density with
  location, and `CMP_DENSITY: PASS|FAIL`. `csv=` writes every window; `fail=1` aborts the run on FAIL.

SKY130 m1..m4 pattern-density rules (m*.pd.1 min 0.70, m*.pd.2a 700 um windows stepped by 70 um):
```text
exec density d1:68:20 700 0.70 1.0 step=70 extent=0,0,1500,1200
```

## KLayout reference + dummy fill: `src/regress/ebeam_mc/sky130_cmp_metalfill.py`
```bash
klayout -b -r src/regress/ebeam_mc/sky130_cmp_metalfill.py -rd in=design.oas -rd layers=met1,met2 \
    -rd fill=1 -rd out=fill.oas -rd report=rpt.txt [-rd csv=prefix] [-rd extent=x0,y0,x1,y1] \
    [-rd window_um=700 -rd step_um=70 -rd min_d=0.70 -rd max_d=1.0 -rd target=0.72]
```
- Layers by GDS number (li1 67/20, met1..met5 68..72/20) or explicit `L/D`; extent = `extent`,
  else the top cell's prBoundary (235/4), else the layer bbox. Same window convention as `exec density`.
- Fill: per-layer legal square tiles (met1/2 3.0/0.3 um, met3/4 3.0/0.4 um, met5 3.2/1.6 um, li1 1.0/0.5 um),
  whole tiles only (a tile touching the keep-out is dropped, never trimmed: no slivers), added
  greedily to the cells of failing windows (lowest window first) up to `target`; a tile is refused
  if it would push any window containing it above `max_d`. Every window is re-checked after fill,
  plus a width check and a keep-out check of the fill itself. Output: original layer + fill on `L/99`.
- li1/met5 have no SKY130 pd rule: they are skipped unless `min_d` is given.

## Regression
`src/regress/cmp_density/run_density_regression.sh [MAGPARSER.exe] [workdir]`: synthetic die
(dense macro arrays + sparse routing, prBoundary larger than the metal). Checks that MAGPARSER and
KLayout agree on every window density (|diff| < 2e-6), that the unfilled layers FAIL, and that the
KLayout fill, OR-ed back in MAGPARSER, PASSes.

# Multibeam mask writer data prep: `src/db/db_multibeam_writer`
```bash
db_multibeam_writer in.oas out.oas layer=L/D [pixel_nm=20] [field_um=200] [dac_bits=16] [beams=256]
    [current_nA=1] [dwell_ns=100] [dose_uC_cm2=100] [sigma_short_nm=10] [fog_sigma_um=10] [eta=0.5]
    [passes=1] [iters=12] [tol=0.02] [mode=meander|raster] [out_layer=9000] [report=file]
```
- Reads exact polygons (flattened hierarchy, file dbu), gray-level pixel coverage (exact in x,
  4 sub-rows in y), double-Gaussian PSF exposure with zero padding (long range on a block-averaged
  grid), fixed-point proximity correction to E = 1 on covered pixels.
- Writes `out.oas` (shots = runs of equal dose code on `out_layer`, datatype = dose class),
  `out.oas.shots.csv` (all shots, full codes) and the report. `pass=true` requires PEC residual <= tol,
  no clamped pixels, per-pass dwell <= `dwell_ns`, and a written OASIS; exit 1 otherwise.
- The grid is capped at 20M pixels: raise `pixel_nm` or split the layout (no silent coarsening).
