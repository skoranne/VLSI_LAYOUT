# CMP Density Check and Metal Fill (SKY130)

## Purpose
- CMP (chemical-mechanical polishing) density compliance for metal layers.
- Dummy metal fill generation for under-minimum-density windows to reduce dishing/erosion risk.

## MAGPARSER command
```text
exec density <db:layer> [window_um] [min_density] [max_density]
```
- Computes layer bbox, polygon area, global density = area/bbox_area.
- Reports PASS/FAIL against `[min_density, max_density]`.
- `window_um` enables window-grid scan/report (tile count / bad-tile count). SKY130 metal density target typically ~0.20-0.80 (design/rule dependent).

Example:
```text
exec density d1:met1 100 0.20 0.80
exec density d1:met2 100 0.20 0.80
```

## KLayout CMP check + dummy fill (RBA)
`src/regress/ebeam_mc/sky130_cmp_metalfill.rb`

```bash
/usr/bin/klayout -b -r src/regress/ebeam_mc/sky130_cmp_metalfill.rb \
  -rd in=<SKY130.mag|.gds|.oas> -rd out=/tmp/sky130_metalfill.gds \
  -rd report=/tmp/sky130_cmp_report.txt \
  -rd window_um=100 -rd min_d=0.20 -rd max_d=0.80 -rd target=0.35
```

Behavior:
- Scans selected metal layers (`li1,met1..met5` name match).
- Computes global density and window density (windowed min/max/bad count).
- For layers below `min_d`, generates dummy square fill grid over bbox:
  - `tile=2.0um`, `gap=0.5um` (script defaults)
  - keepout = source metal sized by 0.5um
  - fill clipped to bbox and `NOT keepout`
- Writes output GDS with original metal + fill on datatype 99 (`layer/99`).

## Ebeam mask-writing checks (SKY130)
`src/regress/ebeam_mc/run_sky130_ebeam_flow.sh`
- Runs SKY130 LI1/POLY mask-writer flow (`sky130_ebeam_flow.jl`).
- Reports contrast, proximity false-positive, missing fraction, phonon/photon share, pass/fail.

## Outputs / evidence
- CMP report: `cmp_density_report.txt` / `sky130_cmp_report.txt`
- Fill GDS: `metalfill_<layer>.gds` (per-layer) or merged output GDS.
- Ebeam flow: shots CSV + `flow_report_*.txt`.
