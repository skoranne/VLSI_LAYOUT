# TSV/HBM curvilinear hierarchical regression

`run_tsv_hbm.sh [--out DIR]` generates a hierarchical OASIS (TSV pillars/rings, HBM micro-bumps/redistribution, dielectric cutouts; overlapping hierarchy, circles/rotated squares) and self-checks:

- hierarchy flatten equivalence (hierarchical vs flattened OASIS, per-layer area)
- BOOLEAN: TRAPBOOL identities + KLayout cross-check (OR/AND/NOT/XOR/BNOTA/A/B) on 5 layer pairs
- RICT vs SCANLINE: `RICTCMP` (TRAP vs RICT, 2 insertion orders) on same pairs
- TOPOLOGY: PNUM CSV emitted per op; TRAPMERGE vs KLayout merge
- MORPHOLOGY: MAGPARSER `GROW`/`SIZE` self-check vs KLayout `sized()`

Env: `MAGPARSER_EXE`, `TRAPBOOL_EXE`, `TRAPMERGE_EXE`, `RICTCMP_EXE`, `KLAYOUT`.
Exit status = number of failed checks.
