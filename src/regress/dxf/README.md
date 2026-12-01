# DXF reader regression (MEMS shapes)

Tests the rudimentary DXF reader (`src/db/dxf_reader.{hpp,cpp}`, the `db_dxf2oas` tool and the
`ldb_dxf_load` C API).

| File | Role |
|---|---|
| `dxfgen.py` | Minimal DXF writer, plus the exact truth geometry (lines, conics, NURBS) for every loop written. |
| `gen_mems_dxf.py` | 15 MEMS / all-angle cases: comb drive, serpentine spring, involute gear (spline flanks), ring resonator, perforated membrane (HATCH), elliptic cantilever, spiral inductor, torsion mirror, microfluidic mixer, INSERT arrays (rotated, scaled, mirrored, nested), extrusion −Z, all-angle polygons, mixed HATCH edges, rational-spline circle, wide polyline. Every supported entity type is used. |
| `check_dxf.py` | Compares `db_dxf2oas --loops` with the truth, per layer: loop and depth counts; area within perimeter·(tol+√2/2); every vertex within √2/2 dbu of the true curve; every chord midpoint within tol+√2/2. |
| `kl_dxf_check.py` | Independent reader: runs KLayout's DXF import (`klayout -b`) and requires the XOR with our OASIS, shrunk by 3 dbu, to be empty. |
| `run_dxf_regression.sh` | Driver (`--no-klayout` skips the KLayout step). `DXF_OUT=dir` keeps the generated files. |

```
make -C src/db db_dxf2oas
src/regress/dxf/run_dxf_regression.sh
```

Conventions of the reader:
- Units come from `$INSUNITS` (overridden by `--unit`).
- Curves are flattened with a chord sagitta of at most `--tol` dbu.
- Loop nesting depth d goes to datatype `base + d`; the region is D0 − (D1 − (D2 − …)).
- Open LINE/ARC/SPLINE chains are stitched into loops by matching endpoints on the dbu grid.
- Wide polylines become per-segment rectangles with butt ends.
