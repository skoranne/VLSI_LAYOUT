# Memory of long any-angle runs

A CTR with many any-angle operations used 300 to 400 bytes per edge in every operation, kept every
result expanded, and did not give freed memory back. The results are the same as before, trapezoid by
trapezoid; only the storage and the order of the work changed.

| Part | Where | What it does |
|---|---|---|
| Cold layers | `trap_compact.f90`, `design.f90` | An idle trapezoid layer is packed (differences, zigzag, byte planes, zstd) in chunks of 65536. Operations decode the chunks they need and leave the layer packed. |
| Outlines | `outline_store.f90` | The polygons of a layer are kept packed, in chunks of about 4096 vertices with a bounding box each, instead of as coordinate arrays. |
| Banded Boolean | `band_boolean.f90` | One band per thread: decode the chunks near the band, snap, sweep, pack the result. |
| Morphology | `morph_parts` in `anyangle_ops.f90` | The collar is made polygon by polygon from the packed layer; `A OR C`, `A NOT C` run in bands. |
| Heap | `heap_policy.c` | Large blocks go back to the system when freed. With ifx, the runtime's own pools are replaced by the C library's allocator. |

## Why a band gives the one-pass result

The snapped form of an edge depends only on the hot pixels it passes, and a hot pixel within reach of an
edge comes from edges within 1 dbu of it. For the rows `[lo, hi]`, let `W` be the edges that meet these rows,
and `K` be `W` with every edge within 1 dbu of an edge of `W`. Then all hot pixels of `W` are found in `K`, so
snapping `K` gives every edge of `W` its global path, however long it is. The sweep covers only `[lo, hi]`.
Trapezoids cut at a band row are joined again, and the canonical order starts with the lower row, so the
bands one after the other are the canonical list.

`MAGPARSER_AA_BAND_CHECK=1` runs the one-pass Boolean too and compares. `test_band_boolean.exe` does this for
random operands, for the packed outlines and for the morphology.

## Morphology in parts

The trapezoids are read in canonical order. A polygon whose trapezoids all end below the first row of the
next chunk cannot grow any more: its loops and collar are made and packed. The other trapezoids wait for
the next chunk. `OVERUNDER` / `UNDEROVER` do this for both steps on the refined grid.

## ifx: private allocatables

`ifx` does not free the allocatable components of a private variable of a derived type at the end of a
parallel region. Loop bodies that allocate are therefore procedures with local variables.

## Measured

| Run | Before | After |
|---|---|---|
| `q_arr1x2_r015_aa`, 1/16 of the area, ifx, 16 threads: peak memory | 1.86 GB | 0.40 GB |
| `q_arr1x2_r015_aa`, whole, nvfortran on a GB10: peak memory | 37 GB, not finished | 11.0 GB, 124 of 124 checks pass |

The layer digests of the 1/16 run are equal before and after. The times are not compared: the machines were
shared with other jobs.
