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
CONNECT STACK SKY130 bs                  # prints DEFCHECK and NETXCHECK results
exec netxcheck bs bs_errors.oas csv=bs_errors.csv [strict]
exec defcheck bs:met1 self bsd           # the db's own file as the DEF (also bsd_netxcheck.oas)
```

View the errors on the layout with `MAGVIEWER.exe mkBubblesort.oas --errors bs_errors.oas`.
The CLI equivalent is `db_netxcheck mkBubblesort.oas bs_errors.oas --csv bs_errors.csv`.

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
