# Hierarchical execution

`ch_hierarchical.tex` documents everything MAGPARSER and `db_hierbool` run on the cell hierarchy
instead of the flattened design:

- the Booleans (AND, OR, NOT, XOR; HPLAN H0-H6);
- the exact DE-9IM polygon and edge topological selectors (`POLY_*`, H7);
- polygon predicates (AREA, PERIMETER, BBOX_MIN/MAX, RECT) and the maximal-edge predicate
  EDGE_LENGTH (H8);
- the DIMENSIONAL checks WIDTH / SPACE / ENCLOSURE, with any number of thresholds in one pass (H8).

All of them run by minimal promotion (`src/db/hier_min.cpp`, HPLAN H10): the atom is the polygon
(for a Boolean, the box); only atoms in conflict with foreign geometry are promoted to the parent,
each atom is evaluated once per cell, and a placement keeps a variant of its cell that is shared
by promoted set.

The chapter covers the pixel model, minimal promotion and its conflict table, the I0/I1/I2
occurrence classes of the earlier engine and the induction over placement coordinate space. It maps every step to its Lean proof in `lean/HierBoolean/` and to its
tests, and explains how to use these operations.

Section "Pattern grouping, cosets and quantization" (HPLAN H11) is an analysis, not an
implemented stage. It asks whether the top cell's own shapes (rails, straps, routes) can be held
as new cells and arrays, and what quantizing the placement buys:

- the variants of a cell against a periodic pattern are the cosets of the pattern's period
  lattice that its placements meet (`lean/HierBoolean/CosetQuant.lean`, `ctx_coset_iff`);
- pdngen's SKY130HD grid is one 27.14 x 27.2 um unit cell and an array, and a Boolean of two
  patterns on a common lattice is evaluated once (`recut`, `bool_unit`);
- placed cells have at most 59 x 10 = 590 contexts per master; on the 35M DEF, 35.7M placements
  fall in 26,616 classes (9,596 once the +-1 nm placement errors are rounded away);
- sharing a larger group (cells with their piece of the grid) needs tile origins on the grid
  lattice: the 372 tile copies of that DEF land in 266 to 297 of the 590 cosets.

`src/db/regressions/defpdn/coset_census.cpp` takes these counts from a placed DEF:

    g++ -O2 -std=c++17 src/db/regressions/defpdn/coset_census.cpp -o coset_census
    zcat design.def.gz | ./coset_census sky130_fd_sc_hd_merged.lef

Build the PDF from the repository root:

    pdflatex -output-directory=docs/hierarchical docs/hierarchical/hierarchical_standalone.tex

**Hierarchical execution is the MAGPARSER default.** Flat execution is opt-in, in decreasing
precedence:

1. `var execution flat` in the CTR (or `var hier_bool_run 0`);
2. `MAGPARSER.exe file.ctr 64 --flat` on the command line;
3. `MAGPARSER_EXECUTION=flat` in the environment.

Operations that are not eligible for the hierarchical path fall back to flat automatically. So does
an operation whose operands are drawn mostly in the top cell itself (the roots hold at least
4,000,000 boxes of the two layers and at least half of their flat total; `HIERBOOL_ROOT_FLAT=<n>`
sets the box count, 0 switches the rule off, `HIERBOOL_FORCE=1` always runs hierarchically): the
root has no context, so there is nothing to share, and the flat path works in bands. Placements of
cells without any geometry of the two operand layers below them are left out of the operation.

A second rule sends an operation to the flat path when the top cell's own boxes of the owner layer
(A for NOT and the selectors, either layer for XOR and OR, the layer with more top-level boxes for
AND) lie over at least half, and at least `HIERBOOL_ROOT_FLAT`, of the other layer's boxes in the
cells below: the top's evaluation then needs the flat geometry anyway. Power straps over ten
million via pads are the case (`met4 NOT met4` on a lake with a grid: 25 s hierarchical, under a
second flat on the GPU).

MAGPARSER keeps layers flat, so it asks the engine for the flat boxes of a result
(`ldb_hierop_mem`) and takes them from memory. For the selectors, predicates and dimensional checks
the engine may then skip the plan: when the flat operands are at most 48,000,000 boxes and less than
ten times the stored ones, one flat, tiled pass (`src/db/hier_flat.cpp`) costs less than finding out
which polygon is complete in which cell. The region is the same. Plans, polygons and extracted
layers are kept between operations (`HIERBOOL_PLAN_CACHE_MB`, `HIERBOOL_DAG_CACHE_MB`).

Before any of these rules, an operation on layers as loaded that is large (200,000 flat boxes) and shares
little runs on the kept merged layers (`src/db/flat_kernel.cpp`): below 8 flat boxes per box a plan would
handle for Booleans, 20 for selectors and checks, always for SIZE (`HIERBOOL_KERNEL_GAIN`, 0: never). It
takes AND, OR, NOT, XOR, SIZE, uniform GROW, DIM_WIDTH / SPACE / ENCLOSURE and every POLY_ selector, and leaves
layers of more than 150 million flat boxes or half the free memory to what follows. Operands that are results of
earlier operations, or layers of different files, are merged from their boxes and take the same path. The region is the same; the boxes it is cut into may
differ. Figures: `PERF_PLAN.md`.

A third rule sends a Boolean of hardly shared layers to the flat path: when the two layers have at
least 500,000 flat boxes and fewer than 3 of them per box the plan would handle. MAGPARSER has loaded
both layers flat and compact, and wants the result flat, so there the plan is extra work. The boxes
handled are the stored ones, each cell once, plus for every placement the boxes of the cell, at most
32 (the conflicts of a small cell reach all of it, those of a large one its rim); the elements of an
array after the first count a tenth, they share their variants. `HIERBOOL_FLAT_GAIN=<x>` sets the
limit (0: never). A deck of 14 Booleans on li1 / met1 / met2 / met3 / via with 24 threads on a shared
host (single runs, same path within about 15%):

(these figures are without the merged layers, `HIERBOOL_KERNEL_GAIN=0`)

| design | flat boxes per handled box | plan always | flat always | with the rule |
|---|---|---:|---:|---:|
| MICROWATT | 1.1 to 1.2 | 38.6 s | 20.0 s | 20.0 s (flat) |
| MICROWATT array 2 x 1 | 2.2 to 2.4 | 42.4 s | 35.2 s | 38.9 s (flat) |
| MICROWATT array 2 x 2 | over 3 | 39.7 s | 74.1 s | 45.9 s (plan) |
| 1500 x 1500 array of an 8-box cell, 4 Booleans | over 3 | 0.6 s | 8.6 s | 0.7 s (plan) |

All rules are decided from statistics taken when the loader reads the file (boxes per layer in
the tops and in the flat design, and the sampled share of each placement under the tops' boxes of
each layer), so a declined operation does not open the file a second time; reading a
35M-component lake takes about a minute. `LDB_HIER_STATS_VERBOSE=1` prints what the statistics
cost (6 s on that lake).

Slow operations that are left, and the plan for them: `PERF_PLAN.md`.
