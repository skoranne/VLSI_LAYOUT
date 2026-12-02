# Snap-rounding validation

Checks `TrapSnapRound` (`src/trap_merge.f90`) against the definition of snap rounding in
Hershberger, *Improved Output-Sensitive Snap Rounding* (DCG 2008), and *Snap Rounding: A
Cautionary Tale* (SoCG 2025). The write-up is `docs/anyangle/ch03c_snapround_validation.tex`
(a chapter of `ANYANGLE_ENGINE_GUIDE.pdf`).

| File | Role |
|---|---|
| `sr_ref.py` | Independent reference in exact `Fraction`s: half-open pixels, hot pixels, ordered chains, annihilation. |
| `sr_cases.py` | Deterministic adversarial cases from both papers, plus random fuzz generators. |
| `sr_check.py` | Runs `TRAPFIG.exe` on each case. Requires exact multiset equality with the reference, plus properties P1–P6 (Hausdorff ≤ ½, no crossings, endpoints on hot centres, Lemma 3, order preservation, integer-translation equivariance). |
| `run_snapround.sh` | Driver. `--quick` runs the deterministic cases plus 300 fuzz cases; with no option it runs 10 000 fuzz cases. |

```
make -f Makefile.nvf TRAPFIG.exe            # or Makefile.ifx, from src/
regress/anyangle/snapround/run_snapround.sh --quick
```
The exit status is the number of failing cases. `TRAPFIG_EXE` and `SR_JOBS` override the
executable and the parallelism. `sr_check.py` runs the engine with `CUDA_VISIBLE_DEVICES=''`
(the GPU initialisation dominates runs this small).

Last full run: 10 023 / 10 023 cases pass (156 359 ursegments, 343 466 hot pixels,
533 731 fragments).
