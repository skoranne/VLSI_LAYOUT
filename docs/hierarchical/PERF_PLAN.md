# Slow operations of the default (hierarchical) mode: status and plan

Reference: davinci 1.4.0 on MICROWATT, 24 threads, shared host. "Before" is a915dc8 (single run of
2026-12-22). 41 operations in one deck:

| | sum | at least 10 times faster than davinci |
|---|---:|---:|
| before | 556 s | |
| plan kept, results in memory, flat path for hardly shared layers | 41 to 45 s | 14 of 41 |
| merged layers kept (`flat_kernel.cpp`), three runs of 2026-12-23 | 7.0 to 7.5 s | 37 of 41 |
| the same program with `var execution flat` | 44.6 s | |

davinci was run again just before the last two rows, at the same load. The 35 operations it finishes took
360 s there and 5.0 s here (medians). The six OR / XOR were not run again: they passed the limit of 300 s
on 2026-12-22 and count as 300 s. davinci merged all layers beforehand (23 s, not in these times), while
MAGPARSER pays for the merge inside its first operation on a layer.

Below 10 times (the timer resolves 0.01 s): met1 POLY_INTERACT via 8.6, met1 WIDTH 0.20 7.7, met1 SPACE
0.20 6.9, met3 SPACE 4.8. Still a little faster in flat mode: mcon NOT li1 (0.45 s against 0.72 s, which
includes merging mcon for the first time) and via NOT met1 (0.08 s against 0.10 s).

## Why the default was slower than flat (Booleans)

1. The hierarchical result was written as OASIS, read back and flattened: about 60 s of the 66 s of
   li1 AND met1. Now the result is handed over in memory (`ldb_hierop_mem`).
2. Even then the plan was extra work on hardly shared layers: MAGPARSER already holds both operands
   flat and compact and wants a flat result. Now `ldb_hier_stats_decide` rule 3 runs these flat.
3. Selectors, predicates and distance checks planned again for every operation. Now plans and
   layers are kept, and one flat tiled pass is used where that is cheaper (`hier_flat.cpp`).
4. The first hierarchical operation parsed the OASIS a second time. Now the loader hands its model
   over (`ldb_hier_adopt`; files up to `HIERBOOL_KEEP_MB`, default 1024): 2.3 s to 1.7 s for the
   first selector on MICROWATT. Peak memory rises by 0.2 to 0.3 GB, also for a deck that only runs flat.

5. Every operation flattened its layers, found their polygons and merged their boxes again. Now the
   disjoint, merged form of a layer is kept with a grid over it (`src/db/flat_kernel.cpp`), and
   Booleans, selectors, AREA / BBOX / RECT, DIM_* and SIZE are short parallel passes over it. The file is
   split into its layers once, in the background after loading.

14 Booleans and 8 other operations, seconds, without / with the kept merged layers (single runs):

| design | Booleans | others | peak memory |
|---|---:|---:|---:|
| MICROWATT array 2 x 1 | 43.6 / 10.4 | 30.9 / 1.6 | 6.9 / 4.0 GB |
| MICROWATT array 2 x 2 | 45.0 / 20.3 | 57.1 / 3.0 | 12.0 / 6.7 GB |
| SDT_16 | 3.9 / 1.0 | 2.5 / 0.2 | 1.3 / 0.4 GB |
| SDT_16 array 2 x 2 | 7.1 / 3.0 | 11.0 / 0.6 | 3.1 / 1.0 GB |
| SDT_16 array 4 x 4 | 10.3 / 12.1 | 25.9 / 2.2 | 6.6 / 4.6 GB |
| 1500 x 1500 array of an 8-box cell | 0.7 / 18.4 | 1.2 / 0.1 | 0.6 / 2.1 GB |

The last two set the limits: from 8 flat boxes per box a plan handles, a Boolean stays with the plan.

6. Loading decoded the boxes of the file four times (statistics, flatten plan, layer split, plan
   operations) and kept the reader's model. Now they are decoded once, in threads, into layers all
   four share (`src/db/cell_split.hpp`), and the model is emptied once its placements are copied
   in 32 bytes each instead of 200.
7. The result of an operation existed three times on its way to MAGPARSER. Now it is handed over in
   pieces that are given back as they are copied (`flat::Result`). Loops share kept threads.

Items 6 and 7, MICROWATT, 41 operations, the two programs run in turn on the shared host
(before / after): operations 7.1 / 4.8 s, whole run
11.8 / 7.1 s, peak memory 2.8 / 1.8 GB. Four copies of the design, 11 operations: 15.1 / 10.1 s,
8.1 / 4.4 GB.

8. An operation on the result of another one went back to the Fortran flat path. Now its boxes are
   merged like a loaded layer (`ldb_flat_op_mem`), and kept, found again by their content, while a
   later line reads the layer. Layers of two files, and operations the plan refuses, go the same way.
9. INTERACT, CUT, INSIDE_EDGE, ... (the selectors that go box by box) built a tree per operation.
   Now both layers get a grid (`src/db/box_select.cpp`), kept for the next selector. They still
   use the boxes the layer is cut into and return the same boxes.
10. PERIMETER, EDGE_LENGTH, the POLY_ edge selectors, EQUAL / CONTAINS / COVERS / OVERLAPS and
   uniform GROW also run on the merged form.
11. A box over very many others (power straps) was cut by one thread. Now it is cut in bands.

Items 8 to 11, MICROWATT, 24 threads (before / after):

| deck | time | peak memory |
|---|---:|---:|
| sky130, 854 operations | 299 / 59 s | 5.7 / 3.9 GB |
| 15 operations, each on results of others | 92 / 18 s | 13.1 / 5.2 GB |
| the 41 operations above | unchanged | 1.8 / 1.6 GB |

## Still to do, in this order

| # | what | evidence | plan |
|---|---|---|---|
| 1 | A polygon is merged by one thread (many large ones are now spread evenly) | 1500 x 1500 array: 1 s for one net of 9M boxes | cut large polygons into bands |
| 2 | Results of the plan are plain box arrays | MW4x4, 8 Booleans: 13.2 GB peak against 8.0 GB flat | encode compact in `HierHookTry` |
| 3 | Flat OR / XOR of 100,000 to 500,000 boxes is one serial sweep | flat mode, SDT_16 met2 XOR met3 0.9 s; 0.03 s with `MAGPARSER_XOR_VIA_NOT=1` | lower the limit; golden digests need a review first |

Each step: exact XOR against the previous build, the hierbool / hiertopo / hierdim regressions, the
quick tier, and the table above again.
