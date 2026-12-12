# DXF in OASIS: the data-lake schema (version 1)

`db_dxf2oasis` writes an ASCII DXF file into one OASIS file. `db_oasis2dxf` reads it back. Nothing
is lost:

- **DXF.** DXF → OASIS → DXF gives back the input **byte for byte**. This covers every section,
  table, block, entity, xdata, comment and handle, and also code-line padding, CR/LF (even mixed),
  a UTF-8 BOM, a missing final newline, and bytes after `EOF`.
- **OASIS.** OASIS → DXF → OASIS gives a byte-identical OASIS (the writer is deterministic).
- **Other tools.** A lake read and written again by KLayout still gives the identical DXF.
  A lake that lost an entity or a block in another tool is reported, not silently converted.
- **KLayout.** Ordinary tools see the drawing:
  - the region of every DXF layer, equal to KLayout's own DXF import (`kl_dxf_check.py`);
  - entity outlines, texts and points per BLOCK cell;
  - INSERTs as real placements.

Property names and layouts are defined in `dxf_oasis_schema.hpp` (namespace `dxos`). The lossless
DXF model is `dxf_model.{hpp,cpp}` (namespace `dxfm`).

## Principle: the DXF record is authoritative, geometry is a view

DEF is an integer format, so the DEF lake can take coordinates from the OASIS geometry. DXF
coordinates are reals in drawing units with arbitrary text formatting. Rounding them to the dbu grid
would lose information. The DXF lake therefore keeps **every DXF record verbatim**, as the exact
bytes of its lines, and the OASIS geometry is a derived view of those records.

- Each entity's record rides on the first OASIS element that draws it (its *carrier*). An entity
  without a drawing (VIEWPORT, IMAGE, 3DSOLID, custom entities, ...) gets a TEXT carrier with its
  type name.
- Edits made to the geometry in an OASIS tool are **not** written back to the DXF. Deleting a carrier
  deletes the entity, and `db_oasis2dxf` reports that and exits 1.

## Structure

`dxfm::load` tokenises the file into (group code, value) pairs that keep their byte ranges. It then
groups them:

| Level | Content |
|---|---|
| item | a SECTION (from `0 SECTION` to `0 ENDSEC`), or a run of loose pairs (999 comments, `0 EOF`) |
| BLOCKS section | SECTION record, then per block the BLOCK record, its entities and the ENDBLK record, then the ENDSEC record |
| ENTITIES section | SECTION record, entities, ENDSEC record |
| entity | its record plus the records that belong to it: POLYLINE → VERTEX… SEQEND, INSERT → ATTRIB… SEQEND |

Other sections (HEADER, CLASSES, TABLES, OBJECTS, THUMBNAILIMAGE, ACDSDATA, unknown ones) are
stored whole. If a BLOCKS section does not parse as BLOCK … ENDBLK sequences, it is stored whole
too. Bytes after the last complete pair, or after `EOF`, form the tail.

## File properties

| Property | Values |
|---|---|
| `DXF2OASIS` | `[schema, writer, writer version, unit_um, dbu_um, tol_dbu, #items, #entities, #blocks]`. It marks the file as a DXF lake. The counts let the reader detect losses. |
| `DXF_ITEM` | One per item, in file order:<br>`[i, "RAW", bytes]`<br>`[i, "SECTION", name, bytes]`<br>`[i, "BLOCKS"\|"ENTITIES", name, SECTION record bytes, ENDSEC record bytes, #blocks\|#entities]` |
| `DXF_TAIL` | `["T" + tail bytes]` |
| `DXF_LAYERMAP` | One line per DXF layer: `name<TAB>regionL regionD<TAB>drawingL` (`-` when the layer has no region) |

## Cells

- **Blocks.** Every BLOCK becomes a cell. The cell name is the block name, with bytes outside
  0x21–0x7E and `%` written as `%XX`; a `$k` suffix keeps the names unique. The cell carries
  `DXF_BLOCK [item, block#, BLOCK record bytes, ENDBLK record bytes]`.
- **Spaces.** ENTITIES go to the cell of the `*Model_Space` block, or to `*Paper_Space` for group
  67 = 1. When the block does not exist (R12), a cell of that name is made with
  `DXF_SYNTHETIC [MODEL|PAPER]`.
- **Coordinates.** Cell coordinates are drawing coordinates minus the block base point, times
  `unit_um / dbu_um`, rounded.

## Element and placement properties

`DXF_ENT [item, block# (0 for ENTITIES), entity#, bytes]` sits on the carrier of each entity. The
reader sorts the entities by `(item, block#, entity#)`. An element with a repetition repeats its
properties, and identical copies are accepted.

## Views (what other tools see)

| Layer / datatype | Content |
|---|---|
| region `L/D` | Per DXF layer, in the model cell: the region of the CTR path (`decl design d = f.dxf`, `ldb_dxf_load` layer numbers and `--layermap`). Uses the nesting rule, is flattened through INSERTs, and has holes keyholed (`keyhole.hpp`). |
| `10000+k / 0` (`NAME.OUTLINE`) | Entity outlines as zero-width paths, curves flattened to `tol` |
| `10000+k / 1` (`NAME.TEXT`) | TEXT, MTEXT, ATTRIB and ATTDEF strings, with non-printable bytes as `?` |
| `10000+k / 2` (`NAME.POINT`) | POINT |
| `10000+k / 3` (`NAME.OTHER`) | TEXT carriers of entities that have no drawing |

Here k is the index of the DXF layer name in sorted order.

- **INSERT** becomes an OASIS PLACEMENT. The DXF rotation, uniform scale, mirroring (negative
  scales, extrusion −Z) and column/row arrays map exactly to OASIS angle, magnification, mirror and a
  regular repetition. The array vectors are rounded to dbu.
- **DIMENSION** places its anonymous block at the block's base point.
- **No placement view** is written for a non-uniform scale, a non-planar extrusion, an unknown
  block, or a reference that would close a cycle (a self-inserting block). The record is kept all the
  same.

## Tools

```
db_dxf2oasis IN.dxf OUT.oas [--tol dbu] [--dbu um] [--unit um] [--layermap f] [--no-region] [--cblock-mb N]
db_oasis2dxf IN.oas OUT.dxf [--stats]      # exit 0 ok, 1 entities/blocks missing, 2 failure
```

Long strings are split into 8000-byte `"@C "` continuations, as in the DEF lake
(`dos::split_long` / `dos::join_continuations`), so KLayout can read every lake.

Regression: `src/regress/dxf_lake/run_dxf_lake.sh [--no-klayout] [--keep DIR] [extra.dxf ...]`
(see the README there).

Not supported: binary DXF. Save it as ASCII DXF first.
