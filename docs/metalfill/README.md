# CMP Density Check and Metal Fill (SKY130)

## Timing-, DRC- and LVS-aware dummy metal fill: `exec metalfill`, `db_metalfill`

`src/db/metal_fill.cpp` inserts floating dummy metal into the empty space of li1 and met1..met5. It
raises the CMP pattern density of every 700/70 um window toward a target without touching what the
design already passes:

| constraint | how fill respects it | verified by |
|---|---|---|
| **DRC** | Fill shapes meet the layer's width, area, spacing, huge-metal spacing, hole-area and 5 nm grid rules. Each pattern is checked against the rule table before use. Fill keeps `keepout` (Chebyshev distance, hence also Euclidean) from every shape of its layer (all datatypes), from the cut below (L-1/44) and from existing fill. It keeps `gap` from other fill and stays out of glass (76/20, 2.5 um halo) and the die margin. The drawn layout is never modified. | The built-in self-check. `exec drc` markers before == after. The open_pdks `sky130A_mr.drc` deck (KLayout, docker) on design+fill equals `exec drc`. `kl_fill_check.py` |
| **LVS** | Fill touches no conductor or cut of its layer, so every fill shape is an isolated floating island. | Self-check. `kl_lvs_check.py`: KLayout net extraction of li1..met5 with fill = design nets + fill polygons |
| **IR drop** | No drawn shape changes, so the resistive network of every net, power grid included, is the same. Fill carries no current. | `kl_fill_check.py`: merged L/20 XOR (original L/20 + fill) is empty |
| **Timing** | Every candidate tile's coupling to the nets around it is estimated: lateral (same layer, spacing < `s_cut`) and vertical (the layers above and below), with fill treated as grounded (an upper bound for floating fill). Tiles are taken cheapest first. A tile is refused when any signal net's added C would exceed `dc_max` × that net's wire C. Net C is the area + fringe of the net's union per routing layer (sky130 LEF values, `c_scale` 0.85). Supply nets (labels VPWR/VGND/VDD/VSS/..., else the nets ≥ 20× larger than any other) are exempt. Wire delay is RC, so Δdelay/delay ≤ ΔC/C_wire ≤ `dc_max`. | `fill_cap_fdm.jl`: the estimate is ≥ the 2-D field-solver coupling for met1 and met3, at every spacing ≥ the keepout, lateral and both vertical cases. The final budget is re-checked over all nets (`nets over budget=0`) |

Nets come from a union-find over li1/met1..met5 (datatypes 20, 16) joined through mcon and via..via4.
On cra and bimc the net count equals KLayout's extraction (7756, 13766).

### Patterns

Each layer runs one or more passes, coarse to fine. Every pass sees the fill of the earlier passes.
Dimensions are in um.

| pattern | meaning |
|---|---|
| `square:S:G:K` | S×S tiles, gap G, keepout K, aligned lattice ("waffle") |
| `stagger:S:G:K` | as square, odd rows shifted by half a pitch |
| `bar:L:W:G:K` | L×W bars along the layer's preferred direction (met1/3/5 H, li1/met2/met4 V) |
| `brick:L:W:G:K` | bars, odd rows (columns) shifted by half a pitch |
| `slot:S:G:K:BW:SW` | slotted S×S tile: BW-wide bars between SW-wide slots, joined by BW end strips. Slot area must be ≥ the hole-area rule and SW ≥ spacing |
| `track:W:G:K[:E[:LMAX]]` | wires of width W centred on every E-th routing track (LEF pitch/offset). They break around obstacles and are cut into segments ≤ LMAX with end gap G; short segments meeting the area rule are kept |

Default passes:
- met1/met2: `stagger:2.0:0.8:1.5,square:1.0:0.4:0.8,square:0.6:0.3:0.5`
- met3/met4: `stagger:2.0:0.8:1.5,square:1.0:0.5:0.8,square:0.8:0.4:0.6`
- met5: `square:3.0:1.6:3.0,square:2.0:1.6:1.6`
- li1 (only when listed in `layers=`): `square:1.0:0.5:0.6,square:0.6:0.3:0.4`

### Usage

```text
exec metalfill <db> [layers=met1,met2,met3,met4,met5] [passes=..] [<layer>.passes=..]
     [target=<0..1>] [max=1.0] [gmax=0.60] [window=700] [step=70] [die=x0,y0,x1,y1] [margin=um]
     [block=76:20:2.5] [timing=1] [dc_max=0.05] [s_cut=1.5] [eps_r=3.9] [c_scale=0.85] [power_nets=auto|none]
     [out=fill.oas] [fill_cell=NAME] [merged=filled.oas] [merged_drawn=1] [report=f] [csv=prefix] [threads=N] [fail=1]
db_metalfill in.oas|gds [same key=value options]
```

- `<db>` is a `decl design` read from GDSII/OASIS. The engine reads the file itself (flat; rectangle-only OASIS
  is streamed, anything else goes through the layout model with polygons fractured and labels read).
- Density is counted per 70 um cell. A cell takes fill until it reaches `target` (default `gmax`), never above `max`.
  The die-average density stays ≤ `gmax`, which defaults to the sky130 clear-area rules (`*.pd.1d` in
  `met_min_ca_density.lydrc`: ≤ 0.60 for li1..met4, ≤ 0.76 for met5). The window statistics follow `exec density`:
  same windows, same clipping.
- Outputs:
  - `out=`: fill only, cell `<top>_FILL`, on the sky130 fill layers 56/28 (li1), 36/28, 41/28, 34/28, 51/28, 59/28 (met1..met5),
    with OASIS repetitions.
  - `merged=`: a flat copy of the input plus the fill. With `merged_drawn=1` the fill goes on the drawn L/20, for sign-off DRC and
    density runs on one mask layer.
  - `csv=` writes per-layer window densities before and after.
- Any `key` can be set per layer: `met3.dc_max=0.02`, `met5.passes=...`.
- `fail=1` stops the CTR when a self-check fails. `MF_MUTATE=keep|gap|touch` breaks the fill on purpose, for the regression.

The CTR flow `src/regress/metalfill/sky130_fill.ctr` (environment `MF_DESIGN MF_WORK MF_DIE MF_OPTS`) runs `exec drc` and
`exec density` before, `exec metalfill`, then the same DRC and density on the filled design.

### Results on SKY130 designs (2026-12-15, spark)

`run_sky130_designs.sh` (KLDRC=1), default options (`dc_max=0.05`):

| design | die | shapes | fill shapes | CTR flow | DRC markers before → after | KLayout deck = exec drc | kl_fill_check | KLayout nets: design + fill = with fill | added C, worst ΔC/C |
|---|---|---|---|---|---|---|---|---|---|
| cra | 240 µm | 0.47 M | 25,520 | 3.7 s | 0 → 0 | yes | PASS | 7,756 + 25,520 = 33,276 | 1.5 pF, 0.050 |
| bimc | 310 µm | 0.71 M | 31,206 | 5.2 s | 2 → 2 | yes | PASS | 13,766 + 31,206 = 44,972 | 2.2 pF, 0.050 |
| acc | 1356 µm | 11.8 M | 301,403 | 49 s | 0 → 0 | yes | PASS | 125,929 + 301,403 = 427,332 | 39.6 pF, 0.050 |
| icache | 2920 µm | 54.3 M | 1.97 M¹ | 6.8 min¹ | 18 → 18¹ | running | running | running | 1.1 GB RSS¹ |

¹ icache: an earlier CTR run, made before the timing-model calibration (`kFringe`, wire grown by h, `c_scale`).
Its self-check passed and its `exec drc` markers were unchanged (18 → 18). The KLayout checks on the
current model were still running at commit time.

Global density before → after (default options):

| design | met1 | met2 | met3 | met4 | met5 |
|---|---|---|---|---|---|
| cra | 0.258 → 0.336 | 0.109 → 0.215 | 0.069 → 0.187 | 0.093 → 0.331 | 0.138 → 0.353 |
| bimc | 0.266 → 0.313 | 0.110 → 0.163 | 0.081 → 0.147 | 0.113 → 0.298 | 0.143 → 0.319 |
| acc | 0.282 → 0.305 | 0.136 → 0.176 | 0.250 → 0.265 | 0.229 → 0.257 | 0.121 → 0.190 |

Trade-off on acc (1356 µm die), met1..met5 global density after fill:

| setting | met1 | met2 | met3 | met4 | met5 | added C, worst ΔC/C |
|---|---|---|---|---|---|---|
| drawn | 0.282 | 0.136 | 0.250 | 0.229 | 0.121 | |
| `dc_max=0.02` | 0.303 | 0.161 | 0.262 | 0.253 | 0.174 | 23.9 pF, 0.020 |
| `dc_max=0.05` (default) | 0.305 | 0.176 | 0.265 | 0.257 | 0.190 | 39.6 pF, 0.050 |
| `dc_max=0.10` | 0.307 | 0.191 | 0.272 | 0.265 | 0.222 | 57.3 pF, 0.100 |
| `timing=0` | 0.307 | 0.202 | 0.291 | 0.307 | 0.369 | not bounded |

Neither the original designs nor any fill meets the per-window minimum of 0.70 that the repository uses
for `m*.pd.1`. In routed std-cell areas the keepouts leave little room, so even `timing=0` reaches only
about 0.31 on met1. The open_pdks precheck (`met_min_ca_density.lydrc`) limits density from above
instead: ≤ 0.60 per layer. Every result here passes that limit.

### Regression

`src/regress/metalfill/run_metalfill_regression.sh [MAGPARSER.exe] [workdir]` (`KLDRC=1` adds the docker deck):
1. `fill_cap_fdm.jl`: the timing estimate bounds the field solution (12 cases).
2. Synthetic SKY130-like blocks from `mk_fill_case.py` (rails with VPWR/VGND labels, routed wires, via stacks,
   L-shaped polygons, a huge met4 strap, met5 straps, glass), 3 seeds × 6 pattern sets
   (default, slot, bar, brick, track, dense stagger). Each must pass the self-check, keep the `exec drc` markers
   unchanged, and pass `kl_fill_check.py` and `kl_lvs_check.py`.
3. Mutations must be caught: `keep`/`gap` (by the self-check and DRC) and `touch` (by the self-check and KLayout LVS).
4. The MAGPARSER CTR flow must leave markers unchanged, and its `exec density` windows must equal the engine's.

`run_sky130_designs.sh WORKDIR design_flat.oas ...` runs the CTR flow and all checks on real designs.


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

## KLayout reference + simple dummy fill: `src/regress/ebeam_mc/sky130_cmp_metalfill.py`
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
