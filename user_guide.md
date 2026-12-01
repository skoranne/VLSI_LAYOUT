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
MAGVIEWER.exe <layout_file> [max_layers] [--hier | -H] [--info | --headless]
```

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
| `Esc` | Quit `MAGVIEWER` |

## Mouse Controls

- **Left-click layer swatch** (top-left panel): Toggle that layer's visibility (bright = visible, dimmed = hidden) and highlight it as active.
- **Left-click All OFF / All ON** (last two outlined buttons in the layer panel): Hide or show all layers at once.
- **Hover main viewport + press `/`**: Inspect exact layout world coordinates in the terminal.

## Notes

- Toggling `R`, `S`, or `T` logs the updated `tree_mode` or `target_depth` value to stdout.
- Sub-pixel culling automatically filters geometry smaller than half a screen pixel (`min_span = 0.5 * zoom`) during interactive navigation.
