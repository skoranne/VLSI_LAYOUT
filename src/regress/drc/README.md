# `exec drc` regression (sky130 BEOL vs KLayout `sky130A_mr.drc`)

This regression checks MAGPARSER's `exec drc` and the stand-alone `src/db/db_drc` against the
open_pdks KLayout deck. KLayout is used only as a black box: we run it and read the markers it
writes. Validation means that, for every rule, KLayout and MAGPARSER report the same marker
count and the same edge pairs, to the database unit (`compare_drc.py --tol 0`). The user-level
description is in `user_guide.md` ("sky130 BEOL DRC") and the rule table is in
`src/db/DRC_SKY130.md`.

## Files

| file | purpose |
|---|---|
| `run_drc.py` | driver: generates the layouts, runs MAGPARSER and KLayout, compares the markers; the exit status is the number of failed checks |
| `gen_drc_unit.py` | one "bad" case per rule (misses it by one 5 nm step, or one dbu for off-grid) and an "ok" twin that meets it exactly, each in its own 40 µm slot; `--cases` writes the slot list as JSON |
| `gen_drc_fuzz.py` | random near-threshold layouts: `--seed --n --size --offgrid --polys --dups` |
| `compare_drc.py` | compares a KLayout `.lyrdb` with an `exec drc` / `db_drc` CSV: `compare_drc.py kl.lyrdb ours.csv [--tol 0] [--show N] [--json out]`; the last line is `TOTAL klayout=… magparser=… rules_differing=…` |
| `gdsw.py` | minimal GDSII writer used by the generators |
| `expected_klayout_counts.json` | per-rule KLayout counts of the generated layouts, used when KLayout is not available |

## Running

From `src/`, after building `MAGPARSER.exe` (and `make -C db db_drc` for the stand-alone tool):

```
python3 regress/drc/run_drc.py --exe ./MAGPARSER.exe                 # unit + fuzz seeds 1,2,3 vs KLayout
python3 regress/drc/run_drc.py --seeds 1,2,3,4,5 --tmp /tmp/drc_rg   # more seeds, keep the files
python3 regress/drc/run_drc.py --no-klayout                          # counts vs expected_klayout_counts.json
python3 regress/drc/run_drc.py --update-expected                     # refresh the JSON from a KLayout run
```

KLayout 0.30 runs from the docker image `hpretl/iic-osic-tools:latest`, with the deck
`/foss/pdks/sky130A/libs.tech/klayout/drc/sky130A_mr.drc` and the options
`beol=true feol=false offgrid=true floating_metal=false seal=false` on flat input. On a shared host,
give docker a memory cap (`--memory=20g`). To use another KLayout, set `KLAYOUT_DRC` to a command
that takes `<in.gds> <out.lyrdb>`.

What gets checked:
1. **Unit layout.** Every rule has the same markers in KLayout and in MAGPARSER (`source=file`).
   Every bad slot carries a marker of its rule, and no ok slot does. `source=layers` is run and
   reported, but it is not a gate.
2. **Fuzz seeds.** Every rule has the same count and the same markers.

## Checking a real design

```
db/db_drc design_flat.oas csv=ours.csv quiet=1                         # or: exec drc d1 csv=ours.csv
<KLayout sky130A_mr.drc on design_flat.oas, same options>  ->  kl.lyrdb
python3 regress/drc/compare_drc.py kl.lyrdb ours.csv --tol 0
```

A flat OASIS file that contains only rectangles is streamed. Files over 64 MB have their layers
read on demand, one rule group at a time, and freed after their last use. Two environment variables
force a mode and are meant for tests: `DRC_LAZY=1` (on demand even for a small file) and
`DRC_NO_LAZY=1` (everything up front). `DRC_NO_STREAM=1` bypasses streaming and uses the layoutdb
model. The results are the same in every mode.

The band workspace is limited by `mem_mb=` (default 1024): bands that would go over the budget wait
for running bands to finish. `threads=` sets the worker count. Neither option changes the results.
`DRC_MEMDEBUG=1` prints the peak RSS of each rule; it resets the process high-water mark, so
`/usr/bin/time` under-reports in that mode. `DRC_DEBUG=1` prints band statistics.

## Reference results (spark, aarch64, 20 cores; 2026-12-11)

`exec drc` / `db_drc` against KLayout, `compare_drc.py --tol 0`; every row has identical markers.

| input | markers (KLayout = ours) | wall | peak RSS |
|---|---|---|---|
| `run_drc.py` unit (84 rules, 180 slots) | 208 | | |
| `run_drc.py` fuzz seeds 1, 2, 3 | 1823, 1614, 1631 | | |
| kexp fuzz layouts fz1–fz24 | 889 … 4159 each | | |
| cra_flat.oas (0.38 M boxes) | 0 | 0.9 s | 100 MB |
| bimc_flat.oas (0.57 M boxes) | 2 (m1.1) | 1.0 s | 128 MB |
| acc_flat.oas (9.7 M boxes) | 0 | 13.2 s | 0.75 GB |
| icache_flat.oas (54.3 M boxes, 156 MB) | 18 | 1:35 | 2.03 GB |
| icache, `mem_mb=512` | 18 | 2:04 | 1.99 GB |

The icache run before streaming, on-demand layers and the band memory gate took 2:36 with a 7.14 GB
peak.

The band layout does not change the results. A build with a 0.3 µm base halo and 1 µm minimum band height (dozens of
bands on a 40 µm fuzz layout) matches KLayout on the unit layout, fuzz seeds 1–3 and fz1–fz24.
