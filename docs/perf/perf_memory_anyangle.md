# Memory of long any-angle runs

A CTR with many any-angle operations used 300 to 400 bytes per edge in every operation, kept every
result expanded, and did not give freed memory back. The results are the same as before, trapezoid by
trapezoid; only the storage and the order of the work changed.

| Part | Where | What it does |
|---|---|---|
| Cold layers | `trap_compact.f90`, `design.f90` | An idle trapezoid layer is packed (differences, zigzag, byte planes, zstd) in chunks of 65536. Operations decode the chunks they need and leave the layer packed. |
| Outlines | `outline_store.f90` | The polygons of a layer are kept packed, in chunks of about 4096 vertices with a bounding box each, instead of as coordinate arrays. |
| Banded Boolean | `band_boolean.f90` | The threads take a group of bands: decode the chunks near the group once, then snap and sweep one band each and pack the result. |
| Morphology | `morph_parts` in `anyangle_ops.f90` | The collar is made polygon by polygon from the packed layer; `A OR C`, `A NOT C` run in bands. |
| Heap | `heap_policy.c` | Large blocks go back to the system when freed. With ifx, the runtime's own pools are replaced by the C library's allocator; with nvfortran, `malloc_conf` makes its jemalloc return freed pages at once. |
| Disk store | `cold_file.c`, `cold_file_api.f90` | Above a memory threshold new packed blocks go to an unnamed file in `temp_folder`. Blocks are shared by copies of a layer and freed with the last one. |
| Outline coder | `db/contour_codec.cpp`, `db/contour_model.hpp` | Range coder for the outlines on disk. |
| Trapezoid coder | `db/trap_codec.cpp` | Range coder for the trapezoids on disk; it follows the outlines up through the set. |
| Shape stream | `ldb_stream_shapes` in `db/layoutdb.cpp` | The exact polygons of an OASIS file, a window of CBLOCKs at a time, instead of a model of the whole file. |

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

## Masks larger than the memory

A flat curvilinear mask is one polygon per contact or line end with some hundred short edges each, and nothing
repeats exactly. What is redundant is the smoothness: the next edge is nearly the last one, turned a little.

| Bits per vertex, contours of an ILT mask | |
|---|---|
| OASIS, all-angle point list (type 4), DEFLATE | 18.2 |
| Byte planes, zstd level 1 (chunks in memory) | 14.5 |
| OASIS, double-delta point list (type 5), DEFLATE | 10.7 |
| `contour_codec`, 64k vertices a chunk | 8.7 |

`contour_codec` predicts an edge from the two before it and from the last polygons with the same start, and codes
the difference with adaptive binary models. For the trapezoids of a merged layer:

| Bytes per trapezoid | ILT mask | Rotated layout | Manhattan |
|---|---|---|---|
| As stored in the sweep | 40 | 40 | 40 |
| Byte planes, zstd | 10.3 | 10.6 to 11.3 | 2.8 |
| `trap_codec` | 1.2 | 2.4 | 3.3 |

Nearly everything about a trapezoid follows from the one below it, so `trap_codec` codes one new edge per
trapezoid. It runs at about one million trapezoids a second and thread, ten times slower than zstd, and is used
for the blocks on disk (`MAGPARSER_COLD_CODER=1`: also in memory). Both coders carry a CRC, and the order of a
decoded set is checked, so a damaged block is an error and never another geometry.

The path of a flat file (`decl design`, `var anyangle 1`):

1. The box stream gives the layers that hold rectangles only, and the names of the layers with slanted shapes.
2. `ldb_stream_shapes` gives the polygons of those layers in batches of up to 8 million vertices, which are packed.
3. If the file is not in rows, `OutlineRegroup` sorts the polygons: an external radix sort with at most 16 million
   vertices in memory. Without it, every band would have to decode most of the file.
4. The merge runs in bands. `exec oasout` writes the result chunk by chunk.

What still grows with the file is an index of about 200 bytes per chunk of 32768 vertices (some 3 GB for 1 TB), and
the edges on one row: a band goes over the whole width. So on a wide mask the bands are thinner than the polygons,
and three things matter there:

- The bands of a group share the decoded chunks. When each band read its own, a strip as wide as a 1 TB mask was
  decoded about 40 times.
- The edges near a band are found with a profile, the lowest and the highest row of its edges in each column.
  The square grid used before was too coarse there and gave a band eight times the edges it needs.
- The trapezoids on the cut rows are packed, and joined from the first band to the last. All of them at once
  would not fit in memory.

The number of threads is reduced when their bands would take more than half of the free memory.

`OutlineRegroup` sorts by the first row of the polygons, and by the first column where too many begin on the same
rows, as on a mask of regular rows.

A file with a hierarchy is read once for its placements and once for its shapes. Its boxes still go through the
full reader, with the model in memory, and so do designs with library files and GDSII.

`BandPrepare` notes the polygons that touch themselves, which are few. Before, every band resolved them again.

## ifx: private allocatables

`ifx` does not free the allocatable components of a private variable of a derived type at the end of a
parallel region. Loop bodies that allocate are therefore procedures with local variables.

## Measured

| Run | Before | After |
|---|---|---|
| `q_arr1x2_r015_aa`, 1/16 of the area, ifx, 16 threads: peak memory | 1.86 GB | 0.45 GB; 0.34 GB with `MAGPARSER_COLD_RAM_GB=0` |
| `q_arr1x2_r015_aa`, whole, nvfortran on a GB10: peak memory | 37 GB, not finished | 5.5 GB with `MAGPARSER_COLD_RAM_GB=1` (11.0 GB before the disk store), all 124 checks as expected (120 pass, 4 negative controls fail) |

Flat masks of ILT contours (162 vertices each, in random order), ifx, loaded and merged:

| Vertices | OASIS file | `MAGPARSER_COLD_RAM_GB` | Peak memory | Time |
|---|---|---|---|---|
| 7.8 million, full reader (`MAGPARSER_OASIS_STREAM=0`) | 12 MB | | 3.46 GB | 41 s |
| 7.8 million | 12 MB | 0 | 0.36 GB | 27 s |
| 62 million | 98 MB | 0 | 0.78 GB | 88 s |
| 499 million | 782 MB | 0 | 0.75 GB | 1200 s |
| 62 million, one row of cells as wide as a square 1 TB mask | 98 MB | 0.3 | 3.34 GB | 145 s |

All with 16 threads on a machine shared with other jobs, so the times are rough. No file larger than 782 MB was
tried. The last row stands for a file of 1 TB (some 5e11 vertices): its bands need what those of the strip need, and the
index some 3 GB more. At 0.4 million vertices a second, one such machine would take about two weeks.

The layer digests of the 1/16 run are equal before and after. The times are not compared: the machines were
shared with other jobs.
