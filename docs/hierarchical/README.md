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

Operations that are not eligible for the hierarchical path fall back to flat automatically.
