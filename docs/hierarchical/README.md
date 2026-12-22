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

Both rules are decided from statistics taken when the loader reads the file (boxes per layer in
the tops and in the flat design, and the sampled share of each placement under the tops' boxes of
each layer), so a declined operation does not open the file a second time; reading a
35M-component lake takes about a minute. `LDB_HIER_STATS_VERBOSE=1` prints what the statistics
cost (6 s on that lake).
