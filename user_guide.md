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
