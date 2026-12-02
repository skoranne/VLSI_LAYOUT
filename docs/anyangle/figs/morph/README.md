# Data and figures for the morphology validation chapter

Chapter `docs/anyangle/ch04b_morph_validation.tex` ("Morphology on Curvilinear Designs: Validation against
KLayout") of `ANYANGLE_ENGINE_GUIDE.tex`. Everything here is either measured data from the 2026-12-01 sweep
or a script that turns it into a figure or table.

| file | what | made by |
|---|---|---|
| `summary.json` | verdict counts per check, per-design results, BAD count per stage of the work | `summarize.py` |
| `tab_morph_designs.tex` | per-design longtable (Table "Per-design results") | `summarize.py` |
| `morph_numbers.tex` | `\Morph...` macros with the headline numbers used in the text | `summarize.py` |
| `cases.json` | clipped polygons (input, KLayout, before, after) of every corner case in the figures | `dump_cases.py` |
| `jobs.json` | which file/layer/window each case is clipped from (sweep dirs on /scratch1) | hand-written |
| `threshold.csv` | KLayout tip reach of thin spikes vs \|sin turn\| (three spike lengths, d = 300) | `kl_threshold_data.py` |
| `tip_final.txt` | engine GROW tip reach on isosceles triangles, tip angle 10..100 deg, d = 1000 | `src/regress/curvi/tip/run_tip.sh` |
| `fig_morph_*.pdf` | the five figures | `make_morph_figs.py` |
| `kl_loops.py` | copy of `src/regress/curvi/kl_loops.py` (even-odd fill of the exact loop export) | |
| `rational_fused.json` | rational golden cases (exact, chain, fused OU/UO), tube violations, k sweep (2026-12-02) | `make_rational_fig.py extract WORK KSWEEP` |
| `fig_morph_rational.pdf` | fused OVERUNDER/UNDEROVER vs the exact result (Section "Fused OVERUNDER and UNDEROVER") | `make_rational_fig.py` |

The "before" geometry in `jobs.json` comes from runs of commit 82b7328 (`o1`, `o2`, `F_*` dirs); the "after"
geometry from the final sweep (`H_*` dirs). Those run directories are not in git (they are hundreds of MB);
`cases.json` keeps exactly what the figures need.

Regenerate:

    # 1. the sweep (see src/regress/curvi/README.md)
    cd src/regress/curvi
    ./run_morph.sh OUT persian/*.oas persian_shadow/*.oas dxfout/*.oas
    SEL=66/20,65/20,67/20,68/20,69/20 DISTS="0.05 0.1 0.3" ./run_morph.sh OUT_SDT clips/SDT16S_R0*_W*.oas
    # 2. tables and numbers
    cd docs/anyangle/figs/morph
    python3 summarize.py OUT OUT_SDT
    # 3. case geometry (KLayout >= 0.30, e.g. in the IIC-OSIC-TOOLS image), then the figures (matplotlib)
    klayout -b -r dump_cases.py -rd jobs=jobs.json -rd out=cases.json -rd here=$PWD
    python3 make_morph_figs.py
    # 4. the guide (from the repo root; run twice for references)
    pdflatex ANYANGLE_ENGINE_GUIDE.tex && pdflatex ANYANGLE_ENGINE_GUIDE.tex

The stage counts in `summarize.py` (43, 60, 27) are from earlier sweeps of this work and are hard-coded;
the last stage is computed from the sweep given on the command line.

Fused OVERUNDER/UNDEROVER figure (data from `src/regress/curvi/rational/run_rational.sh WORK` plus a k sweep of
the fused ops, one line per k: `<case> K=<k> dA=<a> PASS|FAIL out=<o> in=<i>`):

    python3 make_rational_fig.py extract WORK ksweep_fused.txt
    python3 make_rational_fig.py
