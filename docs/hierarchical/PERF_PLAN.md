# Slow operations of the default (hierarchical) mode: status and plan

Reference: davinci 1.4.0 on MICROWATT, 24 threads, shared host. "Before" is a915dc8, "now" is the
working tree of `perf/hier-ops` on 2026-12-23 (two runs; "before" and davinci are single runs of 2026-12-22).
41 operations: before 556 s, now 41 to 45 s.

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

Interleaved runs of the 14 Booleans on the 2 x 1 array: default 37.2 / 36.8 / 36.6 s, flat 37.0 /
37.1 / 36.6 s. On the 2 x 2 array li1 XOR met1 alone: default 11.6 s, flat 22.1 s (in a long flat
deck an earlier operation has already paid for healing the layers).

## Still to do, in this order

| # | what | evidence | plan |
|---|---|---|---|
| 1 | First flat Boolean of a layer heals it | li1 AND met1 6.1 s, of it `pre.mergeheal` 3.0 s | profile `pre.pnum` (edges + union-find, 2.8 s); skip it when no later operation needs polygon numbers |
| 2 | First operation on a layer builds its polygons | met1 POLY_AREA alone 2.0 s (0.4 s warm; davinci 0.2 s) | parallel polygon build in the plan phase |
| 3 | POLY_INTERACT | met1/via 1.5 s against 0.7 s; via/met1 1.2 s (not the first operation) against 0.9 s | reuse the polygons of both layers across selectors; stop at the first contact per polygon |
| 4 | Hierarchical results are plain box arrays | MW4x4, 8 Booleans: 13.2 GB peak against 8.0 GB flat | encode the result compact in `HierHookTry`, part by part from `FlatWalk` |
| 5 | Flat OR / XOR of 100,000 to 500,000 boxes is one serial sweep | SDT_16 met2 XOR met3 0.9 s; 0.03 s with `MAGPARSER_XOR_VIA_NOT=1` | lower the 500,000 limit; changes the box decomposition, so golden digests need a review first |

Each step: exact XOR against the previous build, the hierbool / hiertopo / hierdim regressions, the
quick tier, and the table above again.
