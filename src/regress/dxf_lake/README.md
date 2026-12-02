# DXF data lake regression

Tests `db_dxf2oasis` / `db_oasis2dxf`, the lossless DXF ↔ OASIS data lake described in
`src/db/DXF_OASIS_SCHEMA.md`.

| File | Role |
|---|---|
| `gen_dxf_coverage.py` | DXF files that use every part of the format. They contain the HEADER, CLASSES, all TABLES, BLOCKS (model and paper space, a UTF-8 block name with a space, an anonymous dimension block, ATTDEF, nested and self-inserting blocks), and every common entity (xdata, reactors, paper space, custom types, ACIS text, a 50k-vertex HATCH). They also have OBJECTS, THUMBNAILIMAGE and 999 comments. File-level variants: CRLF, mixed EOL, unpadded codes with trailing blanks, BOM plus no final newline, bytes after EOF, and R12. |
| `kl_lake_tools.py` | KLayout side: re-write a lake, delete one entity (mutation), summary. |
| `run_dxf_lake.sh` | Driver. |

Each file must pass these checks:
- DXF → OASIS → DXF is byte-identical.
- OASIS → DXF → OASIS is byte-identical.
- A lake re-written by KLayout still gives the identical DXF.
- For the MEMS and Persian cases, the region layers equal KLayout's DXF import (`../dxf/kl_dxf_check.py`).

A lake with one entity deleted must make `db_oasis2dxf` fail.

```
make -C src/db db_dxf2oasis db_oasis2dxf
src/regress/dxf_lake/run_dxf_lake.sh [--no-klayout] [--keep DIR] [extra.dxf ...]
```
