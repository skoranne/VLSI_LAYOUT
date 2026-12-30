# User Guide

This document covers command-line/layout-flow usage for `MAGPARSER.exe` and `MAGVIEWER.exe`.

## MAGPARSER

`MAGPARSER.exe` parses control (`.ctr`) files, loads designs (Magic/GDSII/OASIS/hierarchical OASIS), runs geometric/boolean/topological operations, and emits outputs.

```bash
MAGPARSER.exe <control.ctr> [max_layers]
```

- `<control.ctr>`: Control file to execute.
- `[max_layers]`: Maximum layer slots (default build-dependent; use a larger value for designs with many layers, e.g. `64`).

### OASIS Input

Load a hierarchical OASIS design with `decl hierdesign`:

```ctr
decl hierdesign d = MW4x4.oas
```

OASIS TEXT records are preserved by default by the layoutdb OASIS reader (unless `LDB_OPEN_LOW_MEMORY`/stream/scan mode is selected by the API caller). TEXT elements include layer, texttype, DBU x/y, and string; they can be iterated through layoutdb APIs `ldb_iterate_texts` / `ldb_iterate_texts_flat`. This supports DEF-converted OASIS flows where net names are carried as TEXT labels.

### OASIS Output (`exec oasout`)

Write computed results to OASIS after operations/self-checks:

```ctr
# Single layer with explicit layer/datatype
exec oasout o:diff_or_poly /tmp/out.oas 65 20

# All non-empty layers of a design db
exec oasout o /tmp/out_all.oas
```

Supported forms (see `src/FASCL.md` for full property/repetition/CBLOCK/STRICT options):

```ctr
exec oasout d1 out.oas                   # every non-empty layer
exec oasout d1:met1 met1.oas [68 20]     # one layer
exec oasout o out.oas [ name=L:D ... ]   # explicit whole-db mapping block
decl output o = out.oas                 # write on flush/end
```

OASIS output options via `var`: `oasis_strict`, `oasis_cblock`, `oasis_repetition`, `oasis_cblock_bytes`, `oasis_cblock_backend`.

### OASIS Stats Tool (`db_oas_stats`)

`src/db/db_oas_stats.cpp` prints stable line-oriented stats for GDSII/OASIS files.

```bash
cd src/db && make db_oas_stats
cd src
./db/db_oas_stats --flat MW4x4.oas > /tmp/MW4x4.stats.txt
```

Usage:

```text
db_oas_stats [--flat|--no-flat] file.gds|file.oas
```

Output records:

```text
FILE <path>
FORMAT <GDSII|OASIS|UNKNOWN>
UNITS_PER_MICRON <f>
TOP <name>
EXTENT <xmin> <ymin> <xmax> <ymax>
LAYER <layer> <datatype> <name|-> <count> <xmin> <ymin> <xmax> <ymax>
TEXT <layer> <texttype> <x> <y> <string...>
TEXT_COUNT <n>
PROPERTY <kind> <cell> <name> <value>
END
```

`TEXT` records report OASIS/GDSII text labels (including DEF net-name labels converted to OASIS TEXT). `TEXT_COUNT` reports total text elements emitted.

### CTR Generation from Stats (`oas_stats_to_ctr.py`)

`src/db/oas_stats_to_ctr.py` converts `db_oas_stats` output into a comprehensive, self-checking `hierdesign` CTR.

```bash
./db/db_oas_stats --flat MW4x4.oas > /tmp/MW4x4.stats.txt
python3 db/oas_stats_to_ctr.py /tmp/MW4x4.stats.txt --design MW4x4.oas -o MW4x4_OASIS_SELFTEST.ctr
```

Options:

```text
usage: oas_stats_to_ctr.py [-h] --design DESIGN [-o OUTPUT] [--out-mag OUT_MAG] stats
  stats                 db_oas_stats output file, or - for stdin
  --design DESIGN       OASIS design path to put in decl hierdesign
  -o, --output OUTPUT   write CTR to this file (default stdout)
  --out-mag OUT_MAG     output mag name in CTR
```

Generated CTRs include layer checks, boolean identities, morphological ops, topological/DE-9IM checks, edge-topological checks, and ASSERT_ZERO self-checks. They can be extended with `exec oasout` steps to write computed outputs.

### MW4x4 OASIS Read/Write Selftest

`src/MW4x4_OASIS_SELFTEST.ctr` is a generated MW4x4 selftest. It reads `MW4x4.oas` as `hierdesign`, runs operations, performs ASSERT_ZERO identity/self-checks, and writes OASIS outputs:

```ctr
exec oasout o:diff_or_poly /tmp/MW4x4_selftest_diff_or_poly.oas 65 20
exec oasout o:diff_and_poly /tmp/MW4x4_selftest_diff_and_poly.oas 65 20
exec oasout o /tmp/MW4x4_selftest_out.oas
```

Run:

```bash
cd src
./MAGPARSER.exe MW4x4_OASIS_SELFTEST.ctr 64
```

### Layer transforms, polygon extents and grid snap

One-operand operators of `exec run`; the second operand is `nothing`, lengths are in microns.

```
exec run m:a = d:L1_D0 MOVE nothing 10 -2.5          # dx dy (also TRANSLATE, MOVED)
exec run m:b = d:L1_D0 ROTATE nothing 90             # 0, 90, 180, 270 about the origin
exec run m:c = d:L1_D0 MIRROR nothing 0              # axis: 0 = x, 1 = y
exec run m:e = d:L1_D0 SCALE nothing 2 [0.5]         # fx [fy], about the origin
exec run m:f = d:L1_D0 TRANSFORM nothing 10 0 90 1   # dx dy degrees mirror_x
exec run m:g = d:L1_D0 EXTENTS nothing               # the bounding box of every polygon
exec run m:h = d:L1_D0 SNAP nothing 0.035 [0.05]     # every coordinate to the grid gx [gy]
```

`EXTENTS` takes a polygon as boxes that share a segment or area; shapes that meet only in a point are
different polygons with a box each (KLayout `extents` with `min_coherence = True`); `EXTENT` / `BBOX` is the one box around the layer. `SNAP` rounds to the nearest multiple of the
grid, ties upwards (KLayout `snapped`), and drops what becomes empty. Both are checked against KLayout by
`src/regress/ctr_ops/run_ctr_ops_regression.sh`. These operators run flat and take box layers only.

### DEF2OASIS data lakes: net cross-check (`CONNECT`, `exec netxcheck`, `exec defcheck ... self`)

An OASIS file written by `db_def2oasis` carries the global file property `DEF2OASIS` (schema
version, writer, design). When `CONNECT` runs on layers of such a file, MAGPARSER cross-checks the
extracted nets against the file's own net properties, once per file:

1. DefCheck, with the file in place of the DEF.
2. The shape-level check (`db/net_xcheck.cpp`). Every SHORT is reported where the two shapes
   overlap, with both net names. Every OPEN is reported piece by piece, with the gap between
   pieces. The markers go to `<db>_netxcheck.oas`.

```ctr
decl design bs = mkBubblesort.oas
var netxcheck 1                          # 0 off, 1 report (default), strict: stop on errors
var connect check                        # CONNECT: auto (default: hierarchical when the members are layers of one OASIS file), flat, hier, check (both, compared)
CONNECT STACK SKY130 bs                  # prints DEFCHECK and NETXCHECK results
exec netxcheck bs bs_errors.oas csv=bs_errors.csv [strict]
exec defcheck bs:met1 self bsd           # the db's own file as the DEF (also bsd_netxcheck.oas)
```

View the errors on the layout with `MAGVIEWER.exe mkBubblesort.oas --errors bs_errors.oas`.
The CLI equivalent is `db_netxcheck mkBubblesort.oas bs_errors.oas --csv bs_errors.csv`.

### Photonics layers: `REGION`, PIC checks and cross-sections

Photonic layouts are all-angle: rings, arc and Euler bends, tapers, rotated cells. Set
`var anyangle 1` before loading such a design. Layers with slanted edges then load as exact
canonical trapezoids, and Booleans and sizing on them run on the exact all-angle engine
(joint snap rounding at 1 dbu). Results match KLayout at the same dbu up to residues thinner
than 2 dbu, and are exact where no rounding is involved (merge, cell extraction, shrink).

**Region statements.** A region is a named layer value. Every operation writes a new region,
so the source layers are never modified.

```ctr
var anyangle 1
decl hierdesign d = chip.oas
REGION wg   = d:L1_D0                      # copy of a layer
REGION ring = d:L1_D0 CELL RING            # cell-scoped: the hierarchy below cell RING only
REGION u    = wg + d:L2_D0                 # + OR, * AND, - NOT, ^ XOR (also OR AND NOT XOR)
REGION all  = d:L1_D0 OR d:L2_D0 OR d:L3_D0  # group op over several layers
REGION clad = wg SIZE 2 MODE 2             # um; MODE 0..5 = KLayout sized() corner modes
REGION halo = wg SIZE 1.5 ROUND 128        # round joins, 128 segments per full circle
REGION core = wg SIZE -0.2                 # negative SIZE shrinks; GROW d / SHRINK d too
REGION trench = wg SIZE 3 - clad           # operators apply strictly left to right
REGION win  = wg BBOX -15 -15 15 15        # clip to a window (um)
REGION m    = wg MERGE
REGION lit  = RING 0 0 9.75 10.25 720      # literal geometry: BOX x0 y0 x1 y1,
REGION dot  = CIRCLE 50 50 5 256           #   POLYGON x y x y ..., RING cx cy r0 r1 n,
                                           #   CIRCLE cx cy r n (um)
o:L10_D0 = REGION u                        # region -> layer of any db (output layer)
```

A region `r` is the layer `region:r` of the memory db `region`. You can use it anywhere a layer
is expected, for example `exec oasout region:u u.oas 10 0`, or as an operand of `exec run`.

Operands are region names or `db:layer`. Operators apply strictly left to right:
`wg SIZE 3 - wg SIZE 1` means `((wg SIZE 3) - wg) SIZE 1`. Use a separate `REGION` for each
sub-term.

`CELL c` needs a `decl design`/`decl hierdesign` of the db; library files of a multi-file
`hierdesign` are not attached. Lengths are in um.

How REGION statements run:

- A compile-time pass (`src/pic_ctr.f90`) runs after m4 and TRS and before the DAG liveness
  scan. It lowers every `REGION` statement to plain CTR and echoes the result between
  `--- BEGIN/END REGION LOWERING ---`:
  - `decl memory region = nothing`, plus `var temporary_layers 2`, so that empty results are
    empty layers;
  - `exec run region:r = A op B`;
  - `exec run ... SIZE nothing d`;
  - `var grow_mode m [nseg]` around a `MODE`/`ROUND` op, restoring the previous mode afterwards;
  - `decl celldesign __cell_<db>_<c> = <c> <file>`;
  - `exec shapes ...`.
- The same primitives are available directly:
  - `decl celldesign d = CELL file.oas`: cell-scoped flatten, both box and any-angle layers;
  - `var grow_mode m [nseg]`: corner mode of isotropic any-angle GROW/SHRINK/SIZE;
    default 2, 6 means round;
  - `exec shapes db:layer <geometry>`.
- Isotropic any-angle sizing in the default corner mode 2 uses the per-edge collar union
  (validated against KLayout on the curvilinear morphology sweep). The other corner modes
  (0, 1, 3, 4, 5, round) build one offset contour per loop, give each corner the corner-mode
  join, and resolve the contours with the positive winding rule. `MAGPARSER_MORPH_CONTOUR=1`
  selects the contour method for mode 2 as well.

**Checks on curved geometry.** These are Euclidean edge-pair checks with KLayout conventions:
a pair is reported when its distance is below the limit, and edges meeting at 90 degrees or
more are ignored.

```ctr
exec widthcheck region:wg 0.4 region:wv       # interior-facing pairs  < 0.4 um
exec spacecheck region:ring 0.2 region:sv     # exterior-facing pairs  < 0.2 um (ring-bus gap)
exec sepcheck region:wg region:ht 0.5 region:sep
exec run t:nothing = region:sv ASSERT_ZERO nothing
```

Each check prints `INFO: PICCHECK <check> <layers> limit_dbu= violations= dmin_dbu=`. The
optional last argument receives the violating edge pairs as marker polygons, so `ASSERT_ZERO`
or `exec oasout` can use them. The checks run in `db/pic_geom.cpp`.

**Waveguide cross-sections.** Use these for a mode solver:

```ctr
exec xsect region:ring 0 -12 0 12 csv=xsect.csv   # cut (x0,y0)-(x1,y1), um
```

It prints `XSECT <layer> k s0 s1 width` for each interval of the cut inside the layer, in um
from the first point, and optionally writes them as CSV. Cut each layer of the stack (core,
slab, heater) to get the 2D cross-section geometry; see `docs/pic/PIC_DESIGN_NOTES.md`.

**Regression.** `src/regress/pic/run_pic_regression.sh [WORKDIR] [--quick]` runs:

- `ctr/region_pic.ctr`, which is self-checking and compares source digests before and after;
- KLayout ground truth (`kl_region_ctr_check.py`, `kl_region_check.py`);
- the router checks.

The router itself (`db_picroute`, C ABI `pic_router_*`) is documented in `docs/pic/ROUTER.md`.
The in-process C ABI for JuliaXLS and other FFI callers is `src/db/pic_api.h`
(`libmagpic.so`: `make -f Makefile.nvf libmagpic.so` in `src/`).

### Wafer warpage from a TSV layer (`exec waferwarp`, NASTRAN MODERN)

```ctr
decl design d1 = tsv_die.oas
exec waferwarp d1:2:0 wafer=300 thick=775 depth=50 dT=-375 excl=3 nr=24 nt=64 out=run/ww
```

This command takes the TSV layer of one die and works out the warpage of the whole wafer after a
temperature change. It builds a NASTRAN-95 plate model, runs NASTRAN MODERN on it and reads the
listing back. The code is in `src/wafer_warp.f90` (module `WaferWarpModule`) and `WaferWarpRef`
in `controlparser.f90`. The regression is `src/regress/waferwarp`.

**Inputs** are `key=value` pairs. Lengths are in um unless a key says mm.

| key | default | meaning |
|-----|---------|---------|
| `wafer` | 300 | wafer diameter, mm |
| `thick` | 775 | total wafer thickness (substrate plus TSV layer) |
| `depth` | 50 | TSV depth, which is the thickness of the TSV layer |
| `dT` | -375 | temperature change, K (a 400 C anneal cooled to 25 C) |
| `liner` | 0 | SiO2 liner thickness inside the drawn TSV hole |
| `unit` | file dbu | um per layout unit. Read from the GDSII/OASIS header if not given, otherwise 0.001 |
| `die` | layout extent | die size `WxH` or `W`, mm. The die origin is the lower-left of the design extent |
| `scribe` | 0 | scribe lane between dies |
| `excl` | 3 | edge exclusion, mm. A die is placed only if it lies entirely inside R - excl |
| `tiling` | die | `die`: dies stepped over the wafer. `uniform`: the die-average density everywhere (closed-form check) |
| `submap` | auto | density inside a die: `tile` (a tiles x tiles map), `die` (the die average), or `auto` (tile when the element is at most half a die) |
| `tiles`, `nr`, `nt`, `nsub` | 16, 24, 64, 8 | density map resolution; mesh rings and sectors; density samples per element side |
| `Esi nusi asi Ecu nucu acu Eox nuox aox` | Si 130 GPa / 0.28 / 2.6e-6, Cu 110 GPa / 0.34 / 17e-6, SiO2 71 GPa / 0.16 / 0.5e-6 | materials (MPa, -, 1/K) |
| `out` | waferwarp | file prefix. The run writes `<out>.inp` (deck), `.out` (listing), `.err`, and `.csv` (x, y, w at each substrate grid) |
| `nastran` | `$NASTRAN_EXE` | executable. The fallback is `…/NASTRAN_MODERN/build/modern/nastran`. Rigid formats come from `$NASTRAN_RFDIR`, otherwise from `<root>/test/rf` |
| `run` | 1 | `run=0` writes the deck and the closed forms only |
| `assert_rtol` | off | stop with an error when \|bow / bow_laminate - 1\| > rtol. Only meaningful with `tiling=uniform` |

**Outputs** are `WAFERWARP` lines:

- the density (die average, tile min/max) and the liner share;
- the model size and f_wafer, the wafer-average density after edge exclusion;
- the closed forms for a uniform f_die: the laminate (Timoshenko) curvature and bow, Stoney's
  curvature and bow, and the laminate layer stresses;
- the NASTRAN results:
  - **bow**: w at the centre minus the least-squares plane through the edge ring. It is negative
    when the edge rises, which is the case on cool-down because the TSV side shrinks more.
  - **warp**: peak-to-valley about the best-fit plane.
  - the curvature fitted from w = a + bx + cy + κ(x² + y²)/2.
  - the ratios to the closed forms.
  - the min/max principal stress in each layer, and the stress in the first CQUAD4 at the centre.
  - the biaxial Cu stress at the centre, assuming iso-strain.

**Model.**

- The TSV layer (depth d) has its own material at each point. The Cu fraction f(x, y) comes from
  the drawn TSV area. The liner fraction is f × perimeter × liner / area. Si fills the rest.
- The layer properties use biaxial Voigt mixing (iso-strain in the plane):
  M = Σ f_i E_i/(1-ν_i), α = Σ f_i M_i α_i / M, ν = Σ f_i ν_i.
- The wafer is a full disc with a polar mesh: a CTRIA3 fan at the centre and CQUAD4 elsewhere.
  It has two plate layers, Si at z = 0 and the TSV layer at its own mid-surface, joined at every
  grid by a CRIGD2 rigid link. This is the Kirchhoff laminate. Each layer keeps its own membrane
  and bending stiffness, so the model does not lock.
- Each distinct element composition gets one PSHELL/MAT1. The load is TEMPD = ΔT with TREF = 0.
  Rigid-body motion is removed by SPCs on the centre grid (123 45) and on one edge grid (2).
- Units are um, uN and MPa.
- With uniform density the curvature is constant, and NASTRAN reproduces Timoshenko's bimetal
  formula to the listing's 7 digits at any mesh. Stoney's formula is the d/t → 0 limit.

**Why a subprocess.** NASTRAN-95 keeps its whole state in COMMON blocks, in open core and in
scratch files. It is not re-entrant, and it expects a deck on stdin and a working directory of its
own. So each analysis runs as one process, set up the same way as `test/run_suite.py`:

- `<out>.work` is the working directory, removed afterwards;
- `RFDIR` is a short link `/tmp/n95rf_mp_$USER`, because NASTRAN holds it in CHARACTER*44;
- the usual `FTNxx`/`DBMEM`/`OCMEM` environment is set;
- the stack is unlimited.

The deck and listing stay on disk for inspection or for a re-run outside MAGPARSER.

**Limits.**

- The model is linear elastic with small deflections. With the defaults (300 mm, 775 um, Cu
  TSVs at 2% density) the bow is about 0.6 mm, comparable to the thickness. A real wafer stiffens
  geometrically and can bifurcate, so the command prints a WARNING when |bow| > 0.2 t.
- The Cu stress is far above yield (about 900 MPa elastic). Plasticity and Cu protrusion would
  relax it, so treat the result as an elastic upper bound.
- Voigt mixing is the iso-strain upper bound for the in-plane stiffness of the TSV layer. It is
  exact for thermal mismatch in a thin layer, but it ignores the 3-D stress around each via
  (keep-out zones).
- Only the uniform ΔT load is modelled: no BEOL films, no gravity, no chuck.
- The TSV layer must be Manhattan. Any-angle layers are not handled.
- A mesh of 48 x 192 (18k grids) takes about 1-2 minutes in NASTRAN-95.

### Antenna check, plasma-induced damage and repair (`exec antenna`, sky130)

```
decl design d1 = chip.gds
exec antenna d1 out=run/ant repair=auto assert_violations=0
exec antenna d1 out=run/b35 bias=35 repair=none
```

`exec antenna` builds connectivity for a sky130 layout, stage by stage through the fabrication sequence. At each stage it checks the PDK antenna rules. It also runs a physics solver for plasma charging and gate-oxide damage, then repairs the violations by inserting diodes and jumpers and checks the result again. The code is `src/antenna_pid.f90`, and the command is dispatched from `AntennaRef` in `controlparser.f90`. The regression is `src/regress/antenna` (see its README). The full write-up (physics, calibration, repair, validation, with TikZ figures) is `docs/antenna/ch_antenna.tex`; build it with `python3 docs/antenna/make_figs.py` and `pdflatex -output-directory=docs/antenna docs/antenna/antenna_standalone.tex` (twice).

**Connectivity.**
- The stages are poly → licon → li1 → mcon → met1 → via → met2 → … → via4 → met5.
- At stage k the net is the union of the shapes from poly up to layer k. A cut joins the conductor below it to the conductor above. Conductors are joined by touching or overlapping boxes.
- Gates are diff ∩ poly. Source/drain diffusion is diff − poly, and it gives diode area (protection) when it is connected at the stage.
- A gate under `hvi` uses the thick oxide.

**Rules.** The rules are those of `sky130A.tech` (magic, partial model):
- sidewall ratio = Σ exposed perimeter × thickness / gate area: poly 50, li1 75, met1–met5 400;
- surface ratio for cuts = area / gate area: licon 3, mcon 3, via 3, via2–via4 6;
- with diode area A_d connected, the limit becomes max(ratio, slope·A_d + offset):

  | layers | slope | offset |
  |---|---|---|
  | met1–met5 | 2200 | 400 |
  | li1 | 0 | 450 |
  | mcon, via | 0 | 18 |
  | via2–via4 | 0 | 36 |
  | poly, licon | no diode credit | |

**Physics.** The solver follows Zhong, *Plasma-induced damage in MOS devices*, PhD thesis, NJIT, 2001: ch. 4, Table 4.1 and eqs. 4.1/4.2.
- During the etch of each stage, the exposed antenna (area A_X) collects the net plasma current: the ion–electron imbalance J_c = J_i·imb(r)·f_e. J_i is the Bohm current of an ICP plasma with density n_e(P) and electron temperature T_e.
- The node charges to the potential V that balances

  A_X J_c (1 − e^((V−V_oc)/T_e)) = Σ A_gate J_FN(V/t_ox) + A_d J_D(V)

  - J_FN is Fowler–Nordheim tunnelling with A = 1.25e-6 A/V² and B = 2.33e10 V/m. The oxides are 4.1 nm (thin) and 11.4 nm (thick).
  - J_D is the reverse photo/leakage current of the diode, which clamps V, plus its forward current.
- The solver bisects for V at each (net, stage, wafer site) in an OpenMP loop. The injected charge Q = J_FN·t_oe (overetch time) accumulates over the stages.
- Outputs per gate:
  - Q_inj, and Q_inj / Q_bd;
  - the damage index D = Q_inj / Q_crit (D > 1 means damaged; Q_crit is scaled by t_thin/t_ox for thick oxide);
  - ΔV_th = D · `dvth` mV.
- **Calibration to the PDK.**
  - D = 1 at met1 ratio 400 at the wafer edge with the reference recipe.
  - The diode photocurrent J_ph is set so that the diode credit matches the met slope of 2200/µm².
- **Recipe dependence.** This is fitted to Table 4.1 (ICP 800 W, SF6/O2, rf bias 0/10/15/35 W → V_dc +16/−70/−132/−203 V).
  - Electron charging falls as f_e = exp(−(16 − V_dc)/T), following eqs. 4.1/4.2.
  - An ion-bombardment term starts above E_ion = V_p − V_dc ≈ 166 eV.
  - The run prints the fit against the measured D_it and δV_fb.
- The wafer profile is imb(r) = imb_c + (imb_e − imb_c)(r/R)², over `sites` radii. The per-site maximum D goes to `<out>_wafer.csv`.

**Repair** (`repair=auto|diode|jumper|none`):
- For each violation, the number of diode_2 cells needed comes from the rule. If it is ≤ `maxdiodes` and the layer has diode credit, diodes are inserted: diff 0.69 × 0.63 + nsdm + licon + an li1 strap to the gate's li1, placed by a clearance search around the gate.
- Otherwise a jumper is inserted. It cuts the longest box of the violating layer next to the gate and bridges the gap on the layer two levels up, through the cuts, so the gate sees only the short piece until the upper layer is etched.
- The edits are written to `<out>_repair.csv` (`op,layer,x1,y1,x2,y2` in µm). The check repeats for up to `maxpass` passes.
- `regress/antenna/gen_antenna_layout.py --repair` applies the CSV to a GDS.

| key | default | meaning |
|---|---|---|
| `diff=… met5= hvi=` | sky130 GDS (65:20 … 72:20, 75:20) | layer for each role, as `layer:datatype` |
| `icp bias vdc` | 800 W, 0 W, from Table 4.1 | ICP power, rf bias power, DC self-bias (overrides bias) |
| `te ne0 mion` | 4 eV, 1e17 m⁻³, 35 amu | electron temperature, density at 800 W, ion mass |
| `imb_c imb_e sites` | 0.01, 0.05, 5 | current imbalance at the wafer centre and edge, number of radii |
| `voc toe` | 10 V, 10 s | open-circuit (floating) potential, overetch time per stage |
| `tox thick_tox qbd dvth` | 4.1 nm, 11.4 nm, 10 C/cm², 10 mV | oxide, charge to breakdown, ΔV_th at D = 1 |
| `jph js qcrit` | from the PDK calibration, 1e-4 A/cm² | diode photocurrent (A/cm²), diode saturation current, critical charge (C/cm²) |
| `repair maxdiodes maxpass` | auto, 1, 3 | repair mode, diodes per net before a jumper is used, passes |
| `out unit` | antenna, from the GDS | file prefix, µm per database unit |
| `assert_violations` | −1 (off) | `error stop` if violations after repair ≠ this value |
| `rules` | pdk | rule table: `pdk` / `lef` (default) (SkyWater PDK Table Ig = tech LEF PWLs: limit = MAX + K·A_diode + bonus, FLT thicknesses 0.35/0.8/1.2 µm, via1 6/36) or `magic` (sky130A.tech antenna section; the regression in `src/regress/antenna` uses it, its expected ratios and limits are from that table) |
| `csv quiet` | 0, 0 | `csv=1` also writes `<out>_<tag>_gates.csv` and `_recs.csv`; `quiet=1` drops the per-net text lines |

**Output lines.**
- `ANTENNA check net=… stage=…` gives area, ratio, limit, status, V_edge and Q_edge.
- `ANTENNA check damage net=…` gives Q_inj, D, Q_inj/Q_bd, ΔV_th and the rule verdict.
- A rank list sorts the nets by physics D next to the rule verdict, and `summary … agree=` counts the nets where rule and physics agree.
- The same lines appear for each repair pass as `after<k>`, and the run ends with `ANTENNA result`.
- On the test layout the rule flags six nets but physics flags two (met1 580/400 and met2 2295/400). Small poly, li1 and mcon overruns, and the thick-oxide case, stay below D = 1, and a net that drives two gates (ratio 294) ranks third by D.

**Limits.**
- The layout is flattened and must be Manhattan. Any-angle layers are rejected.
- Only the partial (per-layer) magic model is used, not cumulative/PAR/CAR LEF rules or PWL diode tables. N-diodes only (the diff under a diode needs nsdm in the layout to be meaningful).
- The plasma model is lumped, with one recipe for every stage.
- The fit uses four 15 nm-oxide samples. Sample #4 is about 10 % off and serves as the prediction check.
- Q_crit and J_ph are calibrated to the PDK rules rather than measured, so D is a relative ranking. Treat it as an absolute lifetime figure only after silicon calibration.
- Diode placement is a local clearance search: it checks diff/poly/li1/licon spacing, but it is not a DRC-clean placer, so run DRC afterwards.

### sky130 BEOL DRC (`exec drc`, `db_drc`)

```
decl design d1 = chip.oas
exec drc d1 csv=run/chip_drc.csv markers=run/chip_drc.oas quiet=1
exec drc d1 only=m1.2,m1.3ab,791_m1.4 threads=8
exec drc d1 source=layers met1=68:20 assert_violations=0
```

`exec drc` runs the sky130 periphery back-end-of-line rules (li1 through met5, plus the off-grid
checks) on a flat layout. The aim is to report what the open_pdks KLayout deck `sky130A_mr.drc`
reports when it runs with `beol=true feol=false offgrid=true floating_metal=false seal=false`: the
same rule IDs, the same count per rule and the same marker edge pairs, to the database unit.

The command is parsed in `src/drc_sky130.f90` and dispatched from `DrcRef` in `controlparser.f90`.
The engine is C++: `src/db/drc_engine.cpp` holds the loader, the rule table and the reports, and
`src/db/drc_checks.cpp` holds the geometric checks. The rule table, with PDK page and deck line
for each rule, is `src/db/DRC_SKY130.md`. The behaviour of each check is specified in
`src/db/SPEC_edge_checks.md`. The same engine is available outside MAGPARSER as `src/db/db_drc`:

```
db_drc in.{oas,gds} [markers=out.oas] [csv=out.csv] [only=id,...] [threads=N] [quiet=1]
```

**Syntax.** `exec drc <db> [key=value ...]`. `<db>` is a design declared with `decl design`.

| key | default | meaning |
|---|---|---|
| `source` | `file` for a `.gds`/`.oas` design, else `layers` | `file`: the engine reads the layout file itself, so polygons keep their exact outlines. `layers`: it checks the MAGPARSER boxes of the design (after healing); use this for a derived design or one read from `.mag`/`.bin` |
| `<layer>=<gds>` | sky130 numbers | with `source=layers` only: the MAGPARSER layer that feeds a DRC layer, e.g. `met1=68:20`. The DRC layers are `li1 licon mcon met1 via met2 via2 met3 via3 met4 via4 met5 areaid_ce` (67:20, 66:44, 67:44, 68:20, 68:44, 69:20, 69:44, 70:20, 70:44, 71:20, 71:44, 72:20, 81:2) |
| `only` | all rules | comma-separated rule IDs to run, e.g. `only=li.5,m1.5` |
| `csv` | none | one line per marker: `rule,x1,y1,x2,y2,value` and the two marker edges `e1x1 … e2y2`, in µm |
| `markers` | none | marker OASIS file: cell `DRC_MARKERS`, one layer per rule (`1000 + rule index`, named by rule ID), each marker as its bounding box |
| `threads` | all cores, at most 16 | worker threads for the banded checks |
| `mem_mb` | 1024 | band workspace budget in MB: fewer bands run at once when their estimated working sets would exceed it (results do not depend on it) |
| `quiet` | 0 | `quiet=1` prints only the rules that have markers |
| `assert_violations` | off | `error stop` unless the total marker count equals this value |
| `rules` | `sky130` | the only rule set |

**Output.**
- `DRC input <file>: N box(es), M rectilinear polygon(s)` reports what was read (`streamed` for a flat rectangle-only OASIS file, see below).
- `DRC rule=<id> count=<n> min_value=<v> first=(x,y) desc="..."` is printed for each rule, and `DRC total=<n> time=<s>` at the end.
- `exec drc` returns the total marker count. With `assert_violations` it stops when the total is different.

**Rule coverage.** There are 84 rule IDs in `DRC_SKY130.md`:
- width, spacing (with notches), huge-metal spacing (m1.3ab, m2.3ab, m3.3cd, m4.5ab), and minimum area and hole area for every metal;
- enclosure of each cut, euclidian, plus the two-adjacent-sides projection rules li.5, m1.5, via.5a, m2.5, via2.5 and via3.5;
- cut-not-covered rules, cut size and rectangularity (`*.1`, `*.1_a`, `*.1_b`), and cut spacing;
- the `*_OFFGRID` vertex checks on the 0.005 µm grid.

**Limitations.**
- **Periphery values only.** `areaid_ce` (81:2) relaxations (li.7/li.8, m2.4_b, …) are not modelled. A warning is printed when the layer is present.
- **No front-end rules.** FEOL (diff, poly, licon-to-poly/diff, wells, implants), floating metal, seal ring and density rules are not checked.
- **Flat, Manhattan input.**
  - A hierarchical file is flattened.
  - Non-Manhattan polygons are skipped, with a warning.
  - With `source=layers`, any-angle layers are rejected.
  - Paths are read as their outlines.
- **`source=layers` checks the box union.** Merged checks (width, spacing, enclosure) match `source=file`. Rules that look at individual input shapes may differ when polygons were broken into boxes: non-rectangular cuts, cut edge length, per-shape enclosure, and off-grid vertices. The regression reports `source=layers` on the unit layout but does not gate on it. Use `source=file` to match KLayout.

**Memory and speed.**
- **Flat rectangle-only OASIS** (the usual output of a flattening step) is streamed. Boxes go from the parser straight into compact per-layer arrays, 16 bytes per box, without building the layout model.
- **Files over 64 MB** are only counted when loaded. Each rule group (li, mcon, met1, via, …, met5) then reads its layers in another streaming pass just before it runs. While the total stays under 24 M boxes, the next groups' layers are read in the same pass. Each layer is freed, together with its off-grid check, after the last group that uses it.
- **Peak memory** is about two layers plus the band workspace. The checks run in horizontal bands with a halo; a band is redone with a doubled halo while it has unresolved geometry, so the results do not depend on the band layout. The bands in flight are limited by `mem_mb`, and the heap is trimmed after each check.
- **Other inputs** (GDSII, hierarchical OASIS, OASIS with polygons or paths on a DRC layer) go through the layoutdb model as before.
- **Example.** On spark (20 cores), `icache` (54.3 M boxes, 156 MB OASIS, 18 markers equal to KLayout's) runs in 1:35 with a 2.0 GB peak RSS. Before streaming it took 2:36 with a 7.1 GB peak. The rest of that peak is mostly the loaded layers and their indexes, not band workspace: `mem_mb=512` gives 1.99 GB and takes 2:04 (see `src/regress/drc/README.md`).

**Regression.** `src/regress/drc/run_drc.py` checks the engine against KLayout as a black box; see `src/regress/drc/README.md`:

```
cd src && python3 regress/drc/run_drc.py --exe ./MAGPARSER.exe --seeds 1,2,3
python3 regress/drc/compare_drc.py kl.lyrdb ours.csv --tol 0      # any layout: KLayout markers vs exec drc CSV
```

### E-beam proximity-effect correction (`exec ebeampec`, CPU or GPU, cuPhoton calibration)

```ctr
decl design d1 = chip.oas
exec ebeampec d1:15:0 alpha=0.03 beta=30 eta=0.7 classes=256 out=run/pec
exec ebeampec d1:15:0 classes=256 backend=gpu host=spark-bc08.local out=run/pec_gpu
```

This command computes one exposure dose per shape of a layer so that the absorbed energy at every
shape edge reaches the resist threshold. This is proximity-effect correction (PEC) for e-beam
lithography. The Fortran side is `src/ebeam_pec.f90` (module `EbeamPecModule`) and `EbeamPecRef`
in `controlparser.f90`. The numerics are in the Python driver `src/ebeampec/ebeampec.py`. The
regression is `src/regress/ebeampec`.

**Inputs** are `key=value` pairs. Lengths are in um.

| key | default | meaning |
|-----|---------|---------|
| `alpha`, `beta`, `eta` | 0.03, 30, 0.7 | forward range, backscatter range, backscatter/forward energy ratio (100 kV on Si) |
| `gamma`, `nu` | 0, 0 | optional third Gaussian: range and weight relative to the forward term |
| `thresh` | 0.5 | resist threshold in half-plane units. The edge of a large pad at dose 1 absorbs 1/2 |
| `interior` | 2 | target factor for a box with no boundary edge (inside a healed large shape) |
| `grid` | beta/10 | backscatter grid pitch |
| `tol` | 1e-10 | GMRES relative tolerance |
| `classes` | 0 | number of logarithmic dose classes, reported after quantisation (0 means continuous) |
| `exact` | 0 | `1`: every Gaussian by exact erf instead of the grid (small patterns only) |
| `correct` | 1 | `0`: report the uniform-dose exposure only |
| `backend` | cpu | `cpu` (NumPy/SciPy) or `gpu` (CuPy: cuSPARSE, cuFFT, cupyx GMRES) |
| `host` | local | ssh host for the solve. The driver and shape table are copied there with scp and the results copied back |
| `python`, `remote_python` | `python3`, `~/venv_cuphoton/bin/python` | interpreters, local and on the host |
| `driver` | `$EBEAMPEC_DRIVER`, else `<exe dir>/ebeampec/ebeampec.py` | driver path |
| `unit` | file dbu | um per layout unit |
| `layer_out` | source layer | layer number of the dose layout |
| `out` | ebeampec | file prefix |
| `run` | 1 | `run=0` writes the shape table only |
| `assert_resid`, `assert_dose=lo:hi` | off | stop with an error when the residual or any dose is outside the bound |

**Outputs.**

- `EBEAMPEC` lines:
  - the solve: backend, device, grid, number of control points, matvecs, residual;
  - the dose min, max and mean;
  - the edge energy min, max and rms, and the CD error estimate, before PEC (uniform dose) and
    after it;
  - with `classes`, the same after quantisation;
  - timings.
- Files:
  - `<out>.shapes`: the box table;
  - `<out>.dose`: index, dose, class, energy before, energy after, edge or interior, per box;
  - `<out>.report`;
  - `<out>.log`;
  - `<out>_dose.oas`, when gdstk is installed: the boxes with datatype = dose class and GDS
    property 1 = dose. This is the usual hand-off to e-beam data preparation.

**Model.**

- **PSF.** psf(r) = Σ w_k exp(-r²/s_k²)/(π s_k²), with s = (α, β[, γ]) and
  w = (1, η[, ν])/(1+η[+ν]).
- **Exact box energy.** The energy at a point from a box is exact and separable:
  ¼[erf((x2-x)/s) - erf((x1-x)/s)][erf((y2-y)/s) - erf((y1-y)/s)].
- **Control points.** Each box gets one control point: the midpoint of its longest edge that lies
  on the true pattern boundary. Edges shared by healed, abutting boxes are skipped. The target
  there is T. A box with no such edge uses its centre, with target `interior`·T.
- **Linear system.** The doses solve A D = t. Forward scattering (s < 3h) is a sparse matrix of
  exact erf terms, cut off at 6 s and found through an STR R-tree. Backscattering is applied as
  three steps: rasterise the dose-weighted coverage with exact pixel fractions, FFT-convolve with
  the pixel-integrated Gaussian, then sample bilinearly at the control points. GMRES solves the
  system matrix-free with a Jacobi preconditioner.
- **CD estimate.** The CD error is 2·max |E − T| / (D · Σ w_k/(s_k√π)), the forward-scatter edge
  slope, over the edge control points.
- **Closed forms reproduced by the regression:**
  - isolated line: E = [erf(w/α) + η erf(w/β)]/(2(1+η));
  - pad edge: 1/2;
  - grating dose: (1+η)/(1+2ηw/p).

**cuPhoton.** NVIDIA's cuPhoton (PyPI `cuphoton`, an astronomy imaging toolkit) is used where its
model *is* the PEC model:

- its `xpois` kernel basis is a sum of Gaussians, exactly the double-Gaussian proximity PSF;
- `ebeampec.py calibrate --ref pattern.npy --img exposure.npy --pixel h` fits the PSF weights to an
  exposure image with `cuphoton.xpois.solve_constant_kernel`, which uses GPU normal equations on
  CuPy, and scans β. η comes from the fitted energy fractions;
- on a synthetic exposure it recovers β within 0.06 % and η within 0.02 %: 7–16 s on the GB10,
  65 s on the CPU. The 960k-shape benchmark solves in 1.5 s on the GB10 against 4.1 s on this host (see the regression README).

The correction itself does not call cuPhoton, which has no public convolution or linear-solver
API. It uses CuPy's cuFFT and cuSPARSE directly; cuPhoton uses the same cupyx FFT internally.
cuPhoton needs CUDA 13, so it runs on the DGX GB10 (`~/venv_cuphoton` on spark-bc08). It does not
run on this host's K600, where its CPU path is still available in `~/venv_cuphoton_host`.

**Limits.**

- One dose per box. Long boxes are not fragmented, so the dose is right at the control point and
  only approximate along a long edge or at line ends and corners. Fragment the layer first, for
  example with `size`/`grid` operations, for finer control.
- The PSF is radially symmetric and the same everywhere. There is no resist development model,
  no fogging and no charging, and the threshold is a single energy level.
- Layers must be Manhattan.
- Healing changes how boxes are cut, so doses belong to the healed boxes, not the drawn polygons.
- Remote runs need passwordless ssh. The ssh and scp round trip (about 3–4 s) dominates small jobs.

## MAGVIEWER

`MAGVIEWER` (`MAGVIEWER.exe`) is an OpenGL/GLFW layout viewer for VLSI designs backed by a compressed spatial index (16-bit quantized R-Tree + BoxCodec/Zstd chunks + per-layer LRU cache).

## Supported Formats

| Format | Extensions |
| :--- | :--- |
| Magic | `.mag` (default for unrecognized extensions) |
| GDSII | `.gds`, `.gds2`, `.gdsii` |
| OASIS | `.oas`, `.oasis` |
| Single-layer binary / SNAP | `.bin`, `.snap`, `.snaz` |

## Command-Line Usage

```bash
MAGVIEWER.exe <layout_file> [max_layers] [--hier | -H] [--cell NAME] [--errors ERRORS.oas] [--info | --headless]
```

- `--errors ERRORS.oas`: overlay the markers of `db_netxcheck` / `exec netxcheck`.
  - Colours: SHORT red, OPEN orange outline, GAP yellow, PIN_CONFLICT magenta, UNCONNECTED_PIN cyan.
  - Each marker is drawn at least 7 pixels wide.
  - The hover line shows the error under the cursor, with both net names.
  - `n` / `Shift+n` go to the next / previous error, and `e` hides or shows the markers.
  - The MCP tool `goto_error` does the same for the assistant.
- A DEF2OASIS file opens on its design cell (not on an unused LEF abstract); use `--cell` to choose another.

- `<layout_file>`: Path to the input layout file.
- `[max_layers]`: Maximum number of layers to load (default: `256`).
- `--hier`, `-H`: Load GDSII/OASIS using the hierarchical compressed index (default: flat native compressed index).
- `--info`, `--headless`: Print layout/index memory statistics and run headless LOD and detail query benchmarks without opening a window.

## Window Layout

The default `1600 x 900` window is divided into three regions:

- **Main Viewport (right)**: Renders visible layers with filled quads and black outlines (capped at `500,000` quads per layer).
- **Layer Panel (top-left, `200 px` wide)**: 5-column grid of color-coded layer toggles, followed by **All OFF** (dark gray, white inner border) and **All ON** (light gray, white inner border) buttons.
- **Minimap (bottom-left)**: Shows the global layout bounding box with a yellow outline marking the current viewport.

## Keyboard Controls

| Key | Action |
| :--- | :--- |
| `Up` / `Down` / `Left` / `Right` | Pan the viewport (hold to pan continuously; speed scales with zoom) |
| `Z` or `=` | Zoom in |
| `X` or `-` | Zoom out (clamped to full-chip extent) |
| `Ctrl + A` | Reset view to fit the full layout bounding box (global MBR) |
| `R` | Toggle R-Tree LOD mode (`tree_mode`, starts ON) vs. exact box rendering |
| `T` | Increase R-Tree LOD depth (`target_depth + 1`, starts at `2`) |
| `S` | Decrease R-Tree LOD depth (`target_depth - 1`, minimum `0`) |
| `/` | Print world `(X, Y)` coordinates under the mouse cursor to stdout (main viewport only) |
| `N` / `Shift + N` | Next / previous error (`--errors`), zoomed to and printed |
| `E` | Error markers on / off |
| `Esc` | Quit `MAGVIEWER` |

## Mouse Controls

- **Left-click layer swatch** (top-left panel): Toggle that layer's visibility (bright = visible, dimmed = hidden) and highlight it as active.
- **Left-click All OFF / All ON** (last two outlined buttons in the layer panel): Hide or show all layers at once.
- **Hover main viewport + press `/`**: Inspect exact layout world coordinates in the terminal.

## Notes

- Toggling `R`, `S`, or `T` logs the updated `tree_mode` or `target_depth` value to stdout.
- Sub-pixel culling automatically filters geometry smaller than half a screen pixel (`min_span = 0.5 * zoom`) during interactive navigation.

### sky130 dummy metal fill (`exec metalfill`, `db_metalfill`)

```
decl design d = chip_flat.oas
exec metalfill d out=run/fill.oas merged=run/filled.oas merged_drawn=1 dc_max=0.05 fail=1
exec metalfill d layers=met2,met3 met3.passes=slot:5.0:0.6:0.8:0.8:0.4 timing=0
```

`exec metalfill` adds floating dummy fill to li1 and met1..met5 so that the CMP pattern density of every
700/70 um window approaches a target, while it keeps:
- **DRC:** width, spacing, huge-metal spacing, area, hole-area and grid rules, plus a keepout from all conductors.
- **LVS:** every fill shape is an isolated island.
- **IR drop:** no drawn shape changes.
- **Timing:** each signal net's added coupling stays within `dc_max` of its own wire C. The coupling is a
  conservative estimate, checked against a 2-D field solver.

Patterns: `square`, `stagger`, `bar`, `brick`, `slot` and `track`, in any number of coarse-to-fine passes per
layer. The engine is `src/db/metal_fill.cpp`. Options, the verification, results on SKY130 designs and the
regression (`src/regress/metalfill/`) are in `docs/metalfill/README.md`. The CTR flow
`src/regress/metalfill/sky130_fill.ctr` runs DRC and density before and after the fill.
