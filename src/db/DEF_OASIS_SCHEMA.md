# LEF/DEF in OASIS: the data-lake schema (version 3)

`db_def2oasis` writes a DEF design, its LEFs and the library GDS into one OASIS file.
`db_oasis2def` reads that file back into the DEF and the LEFs. Nothing is lost:

- **DEF.** DEF → OASIS → DEF is semantically equal (`regressions/def2oas_rt/defdiff.py`).
- **LEF.** The LEFs come back token-for-token.
- **OASIS.** Converting the rebuilt DEF and LEFs again gives a byte-identical OASIS.
- **KLayout.** Ordinary tools see the expected geometry. The layers follow the KLayout LEF/DEF
  `.map` used by the flow, vias are `VIA_<name>` cells, and component names use property 61.
  On SDT_16 a KLayout XOR against the flow's `*.klayout.gds` is 0 on every layer, and the labels match.

Property names, flag bits and value layouts are defined once, in `def_oasis_schema.hpp` (namespace `dos`).
The LEF/DEF model and the parsers and writers are in `lefdef_model.{hpp,cpp}`.

## Principle: geometry is authoritative, text fills the rest

Whatever has geometry is stored as geometry. The reader takes these values from the OASIS records,
not from text:

- component location and orientation;
- every wire point and extension;
- via positions and orientations;
- RECT patches;
- special-net POLYGON/RECT/VIA forms;
- placed pin shapes.

A record whose geometry is only a *view* of token data carries `DEF_DERIVED` and is ignored on read.
Examples are the DIEAREA box, pin labels, extra map targets of a shape, and the fallback geometry
of a segment kept as text.

Statements without geometry are kept as canonical token text, in their original order. These
include ROW, TRACKS, VIAS, REGIONS, GROUPS, SCANCHAINS, BLOCKAGES, FILLS, NONDEFAULTRULES,
PROPERTYDEFINITIONS, BEGINEXT, net and component `+` clauses, and every LEF statement. Unknown
clauses are kept verbatim, so nothing is dropped.

## Layers

The KLayout `.map` (`--map`, for example `regressions/def2oas_rt/data/sky130A.map`) assigns the
layers. Without a map a built-in SKY130 default is used.

| Data | Purpose in the map |
|------|--------------------|
| Regular wires | NET |
| Special wires | SPNET |
| Vias | VIA |
| Pins | PIN (every target) |
| Labels | LABEL, at the centre of the last pin shape per layer, with the name unescaped |
| LEF abstracts | LEFPIN, LEFOBS |
| Die area | DIEAREA |

The map text is stored as the `LEFDEF_LAYERMAP` file property, so the reader needs no map.

## Cells

| Cell | Content | Properties |
|------|---------|-----------|
| library cells (`--cells`) | full copy of the GDS cell (boxes, polygons, paths, texts, AREFs) | none |
| missing masters | empty cell (LEF abstract still available) | none |
| `VIA_<name>` | via geometry (DEF VIAS, LEF VIA, or VIARULE-generated incl. PATTERN) | `DEF_VIA [name, "DEF"/"LEF", text]` |
| `<macro>$LEF` | LEF PIN/OBS shapes on LEFPIN/OBS layers; pin-name texts on LEFLABEL | `LEF_MACRO [name, file#, item#]`; shapes `LEF_SHAPE [pin \| "OBS", layer]` |
| top (= DESIGN) | see below | `DEF_ITEM`, `DEF_NETREC`, `DEF_PINREC`, `DEF_COMPREC` |

The design cell is the file's only declared top: the standard property `S_TOP_CELL` names it.
The `<macro>$LEF` cells are library views that nothing places, so they are roots of the cell
graph but not of the design. Readers that flatten a file without being given a top start from
the declared tops (`ldb_default_tops`: the MAGPARSER loader, `ldb_iterate_boxes_flat`/`_hier`,
the extent and top-cell queries, the hierarchical engines). Flattening every root instead would
put all LEF abstracts on top of each other at the origin, on the same layers as the wires
(met1..met5 pins share `<n>:20` with the nets in the SKY130 map).

## File properties

- `DEF2OASIS [schema, writer, writer version, design, DEF units/um, #nets, #components, #pins]`:
  the global property, written first. It marks the file as a data lake written by this translator
  and carries the schema version (`dos::kSchemaVersion`, now 3) and the writer's name and version
  (`db_def2oasis`, `2.1`). Readers look for it among the file properties only: `ldb_oas_info_fileprop`
  (`oasis_tables.cpp`, which also follows CBLOCKs) or `nx::file_info`, so this is fast at any file size.
  `db_oasis2def` warns when the schema is newer than its own. Schema 1 files have no `DEF2OASIS`
  and are recognised by `LEFDEF_SCHEMA`.
- `LEFDEF_SCHEMA [1, "DEF2OASIS"]`
- `LEFDEF_LAYERMAP [map text]`
- `LEF_FILE [file#, path]`
- `LEF_ITEM [file#, item#, text]`: each top-level LEF statement or block, verbatim. These include
  UNITS, LAYER, VIA, VIARULE, SITE, NONDEFAULTRULE, MACRO, PROPERTYDEFINITIONS and EXTENSIONS.
  `db_oasis2def --lef-dir` writes the files back.

## Top-cell properties

- `DEF_ITEM`: the DEF in statement order.
  - `[i, "STMT", text]`
  - `[i, "SECTION", sec, header]` with `[i, "REC", sec, rec#, text]`: a generic section, records as text.
  - `[i, "MSECTION", sec, header]`: COMPONENTS, PINS, NETS or SPECIALNETS. Its records are
    rebuilt from the data below, assigned in order by the header counts.
- `DEF_NETREC [net#, name, special, nconns, conn..., item...]`. Each item is one of:
  - a clause text;
  - `@R`: the position of a routing clause;
  - `@SEG k text`: a segment that cannot be geometry, such as SUBNET or VPIN wiring, kept as text.
- `DEF_PINREC [pin#, name, item...]`. Each item is one of:
  - a clause text;
  - `@PORT`;
  - `@S`: a placed shape, whose geometry is in the shapes;
  - `@ST text`: a shape of an unplaced pin;
  - `@P STATUS x y ORIENT`.
- `DEF_COMPREC [comp#, name, macro, item...]`: a component with no location.

## Element properties

- **Component placements:**
  - `S_GDS_PROPERTY [61, name]`;
  - `DEF_COMP [comp#, name, item...]`, where `@PLACE STATUS` marks where the placement clause stood.
  - Orientation comes from the transform. The DEF lower-left is the transform origin plus the
    rotated LEF SIZE/ORIGIN box.
    So a macro with a non-zero LEF `ORIGIN` sits with its lower-left corner (-ORIGIN in cell
    coordinates) on the DEF point, as the LEF manual and the signoff GDS have it.
  - KLayout 0.30.3's DEF reader leaves `ORIGIN` out (it puts the cell origin on the DEF point).
    `regressions/def2oas_rt/kl_def2gds.py` corrects for that when it builds the KLayout reference.
    `data/negorg` tests all 8 orientations.
- **Pin shapes:** `DEF_PIN [pin#, port#, shape#, copy#, kind (0 LAYER, 1 POLYGON, 2 VIA), layer|via, mods, (POLYGON: x0 y0 x1 y1)]`.
  - Copy 0 is read back. Local coordinates are the inverse of the port placement.
  - A pin VIA is a placement of `VIA_<name>`.
- **Net records:** every PATH, via PLACEMENT, RECT box or geometry-form polygon of a wire carries
  `DEF_NET [net name, net#, seg#, elo, ehi, flags, extra...]`.
  - `seg#` is the wire segment, either the first one or one introduced by `NEW`.
  - `elo..ehi` is the element range the record covers.
  - A wire of zero length, `( x y ) ( x y )`, is a RECTANGLE `[x - ext0, y - w/2, x + ext1, y + w/2]`
    with flag POINT and the point in the extra values (schema 3). An OASIS point list may not be
    empty; schema 2 wrote such a piece as a PATH with an empty point list, which KLayout rejects
    ("Invalid point list: length is zero") and which our own reader dropped, so the wire was
    lost on the way back. Files with zero-length wires written before schema 3 must be converted again.
  - A PATH has 2 points: one DEF segment, centre line, half-width. The path extensions are the
    DEF extensions: half-width for regular nets (or LEF WIREEXTENSION), 0 for special nets, or the explicit `( x y ext )` value.
  - The first record of a segment also carries
    `DEF_WSEG [net#, seg#, clause#, status, shield net, NEW, layer, width, SHAPE, STYLE, TAPER|TAPERRULE, MASK, geo, via, orient]`.
    geo is 0 for the routing-point form, 1 for `+ POLYGON`, 2 for `+ RECT` and 3 for `+ VIA`.
  - Records are sorted by `(seg#, elo)`, so the DEF connectivity order survives record
    reordering by other tools.

Flags (`dos::F_*`):

| bit | name | meaning |
|-----|------|---------|
| 1 | LEAD | record also introduces the point element before it |
| 2 | LEAD_VIRTUAL | that element is `VIRTUAL ( x y )` |
| 4 / 8 | LEAD_EXT / END_EXT | explicit extension at start / end (value = the path's extension) |
| 16 / 32 | LEAD_MASK / MASK | `MASK n` (extra value) |
| 64 | ORIENT | via written with an orientation |
| 128..1024 | LEAD_STARX/Y, STARX/Y | point written with `*` |
| 2048 | GEO | special geometry form |
| 4096 | DO | via array `DO nx BY ny STEP dx dy` (extra values) |
| 8192 | POINT | zero-length wire written as a RECTANGLE (extra values `x y`); the PATH flags apply |

Extra values follow the flags, in this order:

1. lead mask;
2. mask;
3. DO `nx ny dx dy`;
4. RECT anchor `x y` (RECT patches), or the point `x y` of a POINT record;
5. POLYGON first two vertices (geometry-form polygons).

OASIS writers may rotate or reverse a polygon. The reader restores the DEF vertex order from those
two vertices.

## Property cross-check (`db_netxcheck`, MAGPARSER, MAGVIEWER)

`net_xcheck.{hpp,cpp}` checks the geometry of a data lake against its own net properties.

1. **Geometric nets, without properties.** The whole design is flattened: routing, vias, pins and
   the library cells' own metal. On every conductor (the LEF ROUTING and CUT layers, mapped
   through `LEFDEF_LAYERMAP`), shapes that overlap or touch are joined, and so are cuts that
   overlap the metal below or above.
2. **Labels.** Shapes are labelled from `DEF_NET`, `DEF_PIN` (through `DEF_PINREC`), and the LEF
   pins of every component through the `DEF_NETREC` connections. The `<macro>$LEF` shapes act as
   probes on the cell metal under them.
   - The cell metal under all shapes of one instance pin is one terminal.
   - Cell metal that no LEF pin reaches inside its cell is that cell's *internal node*.
   - A LEF pin the DEF connects to nothing gets a label of its own.
3. **Errors**, each at an exact location:

| kind (datatype on layer 1000) | meaning | marker |
|---|---|---|
| SHORT (0) | two nets meet: directly, through unlabelled metal, or on a cell's internal node | the overlap of the two shapes where they meet |
| OPEN (1) | a net is in more than one geometric net | the bounding box of each piece |
| GAP (2) | the closest points between a piece and the rest of its net ("missing via?" across layers) | the segment between them |
| PIN_CONFLICT (3) | one cell shape under LEF pins of two nets | the overlap |
| SHORT_SHAPE (4) | the two whole shapes of a SHORT | each shape |
| UNCONNECTED_PIN (5) | metal of a pin the DEF leaves unconnected touches a net | the overlap |

The error OASIS has top cell = DESIGN, layer names `NETX_*`, and one property per marker:
`NETX_ERROR [kind, net a, net b, layer a, layer b, what a, what b, x1, y1, x2, y2, detail, id]`.
The detail is DIRECT / THROUGH_UNLABELED / CELL_INTERNAL_NODE / UNCONNECTED_PIN, plus TOUCH or
CORNER. The file property is `NETXCHECK [1, source, design, shorts, opens, pin conflicts,
unconnected pins]`. It overlays the original file in KLayout, or in `MAGVIEWER file.oas --errors errors.oas`.

```
db_netxcheck in.oas [errors.oas] [--csv report.csv] [--max-per-pair N] [--max N] [--lines N]
                                         # exit 0 clean, 1 errors, 2 failure
```

In MAGPARSER:

- `CONNECT` on layers of a DEF2OASIS file cross-checks itself once per file. It runs DefCheck
  with the file's net properties as the DEF, then the shape-level check, writing `<db>_netxcheck.oas`.
- `var netxcheck 0|1|strict` controls this; strict stops on errors.
- `exec netxcheck <db> [errors.oas|-] [csv=f] [strict]` runs the shape-level check alone.
- `exec defcheck <db:layer> self|file.oas ...` takes a data lake in place of the DEF.

Results:

- SDT_16 is clean (0 shorts, 0 opens) in about 15 s.
- `bubblesort.def.gz` gives:
  - 11 shorts, where DEF I/O pins on met1 at the die edge lie over cell rails or cell-internal metal.
    A KLayout overlap check agrees.
  - VDD/VSS open, because the DEF has no power routing.
  - 34 clock-buffer power pins that the DEF leaves unconnected.

## Long strings

KLayout's OASIS reader asserts that every string inside a CBLOCK is shorter than 32 KiB. A big LEF
MACRO block can exceed that, so the writer splits every string value longer than 8000 bytes
(`dos::kMaxStr`). The pieces are a first chunk followed by continuation values `"@C <rest>"`.
Readers join them back with `dos::join_continuations`. The text of a long LEF or DEF item is
therefore spread over several values.

## Tools

```
db_def2oasis in.def[.gz] out.oas --lef tech.lef [--lef cells.lef ...] [--cells lib.gds ...] [--map m.map]
             [--no-abstracts] [--check-connectivity] [--cblock-mb N] [--no-strict]
             [--rewrite-def out.def] [--rewrite-lef DIR]
db_oasis2def in.oas out.def [--lef-dir DIR] [--top CELL]
```

- `--check-connectivity` runs a union-find per net. It joins wires, via metals, DEF pin shapes and
  the LEF pin shapes of the connected instances, and reports every routed net that is not one
  component.
- `--rewrite-def` and `--rewrite-lef` write the model straight back, as a parser check.

Regression: `regressions/def2oas_rt/run_roundtrip.sh [--klayout] [workdir]`. It covers:

- `data/coverage.def`, which uses every LEF/DEF 5.8 construct;
- `data/bubblesort.def.gz`, a small routed SKY130 design (1,094 components, 1,130 nets), with
  connectivity and, with `--klayout`, a KLayout XOR of the DEF and of the rebuilt DEF against OAS1.
  These two cases need nothing outside the repository: `data/sky130_mini` is the SKY130 hd library
  cut down to the cells they use, made by `make_mini_lib.py`. They run in about 15 seconds;
- SDT_16 (221k components, 51k nets);
- with `--klayout`, the XOR against the flow GDS of OAS1 and of the rebuilt DEF read by KLayout's own
  LEF/DEF reader.

`regressions/def2oas_rt/run_corpus.py LIST WORKDIR` runs the same round trip and KLayout XOR over a
list of DEFs. Each design can have its own LEFs, library and macro GDS, and flow GDS.

Not converted to geometry: SUBNET and VPIN wiring, which is kept as text with a warning.

## Large designs

`db_def2oasis` holds the DEF model in memory only for `--rewrite-def` (or `DEF2OASIS_INMEM=1`).
Otherwise it scans the file several times through a sliding window (`ldm::scan_def`): one scan
collects the statements, generic sections, pins, unplaced components, used masters and vias; the
net headers, the placements and the wires are each written from another scan, and
`--check-connectivity` takes one more. The output is byte-identical to the in-memory conversion.
`DEF2OASIS_MEM=1` prints the resident size at the stage boundaries. What stays in memory:

- the generic sections and the pins;
- the writer's PROPSTRING table (`str_table.hpp`): the strings in an arena, 4 bytes + the text
  each, de-duplicated exactly through a 12-byte-per-slot index. The first `--spill-mb` MiB of the
  arena (default 4096) are memory, the rest is mapped from an unlinked temporary file in `--tmp`
  (default: the output directory), so the kernel can write it out;
- with `--check-connectivity`, the name and 24 bytes of every component;
- one net at a time (a power net of 10^7 segments is a few GiB for the moment it is parsed).

### Threads

`--threads N` (default: the cores of the host, 16 at most; `DEF2OASIS_THREADS`; 1 = none) moves the
work that does not touch the writer off the scanning thread. The output is byte-identical for
every N.

- `ldm::scan_def` with `DefScan::threads > 1`: the scanning thread only finds the end of each record
  (`Lexer::scan_record`, the token rules of `next()` without building tokens) and collects 256 KiB of
  record text into a batch; worker threads tokenize and parse the batches (`parse_batch`); the
  callbacks run on the scanning thread in file order. At most 2 x threads + 3 batches exist at a time.
  A delivered batch is freed by a worker.
- `DefScan::net_prep` / `comp_prep` run on the parsing thread right after the record is parsed and
  leave their result in `Net::user` / `Comp::user`. `db_def2oasis` builds there everything the writer
  calls need (segment records, layer targets, via cell names, property value lists, long-string
  chunks), so the scanning thread only makes the writer calls. A hook must only read shared data;
  its warnings go to a per-record list (`tl_warn`) and are counted when the record is written.
- `oasis_writer::Options::threads > 1`: a full CBLOCK buffer is deflated by a worker (one `z_stream`
  each, set up like the writer's), and the blocks go to the file in order; whatever needs the file
  position (CELL offsets, table offsets) waits for them (`Impl::sync`).
- The placement scan stops at the end of COMPONENTS (`DefScan::stop_after_components`).
- The writer compares the values of a PROPERTY with the previous ones by their encoded bytes, not by
  a copy of the value list.

`cr_huf_comp_htb_long` routed at 60 % (707 MB DEF, 995,340 components, 552,922 nets, 5,978,936 paths,
5,480,220 vias; 164 MB OASIS, the same bytes in every row; 48-thread host):

| threads | wall | peak RSS |
|--------:|-----:|---------:|
| before (one thread) | 107.5 s | 0.47 GB |
| 1 | 95.7 s | 0.58 GB |
| 2 | 49.0 s | 0.93 GB |
| 4 | 33.0 s | 0.96 GB |
| 8 | 26.4 s | 1.02 GB |
| 16 | 25.3 s | 1.33 GB |
| 32 | 25.1 s | 1.68 GB |

Above 8 threads the scanning thread is the limit (record boundaries, the writer's encoding and the
PROPSTRING index). `db_oasis2def` on that file still loads the whole model with every property value
as a string: 189 s and 44 GB.

The writer keeps no record per placement of a finished cell (its bounding box is folded into the
parent when the placement is written). The PROPSTRING table is written in CBLOCKs of `--table-mb`
MiB uncompressed (default 256), because one CBLOCK holds at most 4 GiB; `oasis_tables.cpp` reads
a table that continues over consecutive CBLOCKs. A special net written as `+ RECT` / `+ VIA`
clauses parses in linear time (it was quadratic in the number of clauses).

| design | DEF | in memory (estimate) | streaming (measured) |
|--------|-----|----------------------|----------------------|
| 500,000 components, 500,002 nets (slice) | 94 MB | 0.99 GB, 4.4 s | 0.21 GB, 5.4 s |
| tiled_35m: 35,748,788 components, 35,644,132 nets | 7.2 GB (678 MB gz) | about 70 GB | 11.6 GB, 530 s, 1.19 GB OASIS |

With the string arena, the linear special-net parse and the streaming connectivity check (2 x 2
`sparc_exu` windows, 576 MB DEF, 1,390,432 components, 419,466 nets, power nets as `+ RECT`;
the bytes written are the same before and after):

| run | before | after |
|-----|--------|-------|
| conversion | 1.3 GB, 358 s | 0.47 GB, 98 s |
| with `--check-connectivity` | 7.1 GB, 201 s (in memory) | 0.61 GB, 111 s |

`db_oascheck in.oas` reads a lake of any size with the record scanner (`oasis_rec`, independent
of the writer; the file is mapped, nothing else is held): the END signature against the bytes,
every record and CBLOCK decodes, no reference number beyond its name table, and the net /
component / pin counts of the `DEF2OASIS` property against the `DEF_NETREC`, `DEF_COMP` +
`DEF_COMPREC` and `DEF_PINREC` records. Exit 0 / 1 / 2.

Readers: a geometry-only open (`LDB_OPEN_GEOMETRY_ONLY`: the MAGPARSER loader, the hierarchical
operations on `.oas` inputs) keeps no properties and no property-string table (70 million
strings for tiled_35m). `db_oasis2def` and `db_netxcheck` need the properties and take about
9 GB per million components + nets, so they do not fit a 35M design on a 128 GB machine; check
those on a slice.
