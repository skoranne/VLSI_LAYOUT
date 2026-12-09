# Wafer-warpage regression (`exec waferwarp`, NASTRAN MODERN)

```sh
cd src/regress/waferwarp
python3 run_waferwarp.py [--exe ../../MAGPARSER.exe] [--nastran $NASTRAN_EXE] [--tmp out]
```

The script writes the TSV test die (`gen_tsv_die.py`, gdstk), fills `waferwarp.ctr.in` and runs
MAGPARSER. It then checks each case's `WAFERWARP` lines against closed forms that it computes
itself, separately from the Fortran: biaxial Voigt mixing, Timoshenko's bimetal formula and
Stoney's formula. It exits 0 when every check passes. Each case leaves `<case>.inp` (the NASTRAN
deck), `.out` (the listing), `.err` and `.csv` (w at each substrate grid) in `--tmp`. The full
MAGPARSER log is `magparser.log`. A run takes about 10 minutes, almost all of it in M4 and T4.

## Fixture

`tsv_die.oas` is a 10 x 10 mm die with 1 dbu = 1 nm:

- Layer 1/0 is the die outline, which sets the design extent and so the die size.
- Layer 2/0 holds the TSVs: 10 um squares on a 40 um pitch, in four 3 x 3 mm blocks, one centred
  in each quadrant. Each block is 75 x 75 array references to one cell.
- That gives 22500 TSVs and 2.25e6 um² of drawn area. The die-average density is f = 0.0225.
  Inside a block the density is 1/16; outside the blocks it is 0.

## Cases

All cases use a 300 mm wafer, 775 um thick, with 50 um deep TSVs and ΔT = -375 K (a 400 C anneal
cooled to 25 C). Unless stated otherwise the materials are Si (130 GPa, 0.28, 2.6 ppm/K) and Cu
(110 GPa, 0.34, 17 ppm/K).

| case | model | check (tolerance) |
|------|-------|-------------------|
| U1 | uniform f_die over the whole wafer, mesh 8 x 32 | NASTRAN bow = Timoshenko (1e-4, the listing has 7 digits); CTR `assert_rtol=1e-5` against the Fortran laminate solution |
| U2 | U1 with a 1 um SiO2 liner (liner share = perimeter x liner / drawn area = 0.4) | as U1 |
| S1-S4 | uniform, thick = 150 / 400 / 1600 / 6400 um (d/t_s = 0.5 … 0.008) | as U1. Stoney's error \|1 - κ_T/κ_S\| must decrease with d/t and be < 3% at the thinnest |
| M1-M4 | stepped 10 mm dies, 3 mm edge exclusion, die-average density per die; mesh nr x nt = 6x24, 12x48, 24x96, 48x192 | differences between successive meshes shrink by at least 2 per refinement; the finest mesh is within 0.5% of the Richardson extrapolate; 0 < bow / bow_uniform(f_die) < 1 |
| T4 | M4 with the 16 x 16 in-die tile map | within 2% of M4 |

Why these tolerances:

- A free plate under uniform layer properties bends to a constant equibiaxial curvature, which the
  plate elements represent exactly (a patch test). So U and S agree to the listing precision at
  any mesh.
- The stepped-die case has no closed form. Its density field is piecewise constant, with jumps at
  die edges and at the edge exclusion, so the ladder converges at about first order. The check is
  on monotone shrinkage and on the extrapolate, not on a rate.

## Results (ifx build, `build/modern/nastran`)

All checks pass (`PASS: 0 failure(s)`). The standalone deck `waferu1.inp` (U1) was also run
through NASTRAN_MODERN's `test/run_suite.py --inp`: rc 0, edge w = 589.7892 um.

| case | t (um) | d/t_s | NASTRAN bow (um) | Timoshenko (um) | Stoney (um) | NASTRAN/Timo | Timo/Stoney |
|------|-------:|------:|-----------------:|----------------:|------------:|-------------:|------------:|
| U1 | 775 | 0.069 | -589.7893 | -589.7893 | -720.13 | 1.0000000 | 0.819 |
| U2 (liner 1 um) | 775 | 0.069 | -336.7485 | -336.7487 | -410.78 | 0.9999995 | 0.820 |
| S1 | 150 | 0.500 | -11231.22 | -11231.22 | -37851.9 | 0.9999997 | 0.297 |
| S2 | 400 | 0.143 | -2071.511 | -2071.512 | -3089.95 | 0.9999997 | 0.670 |
| S3 | 1600 | 0.032 | -143.2680 | -143.2681 | -157.552 | 0.9999996 | 0.909 |
| S4 | 6400 | 0.008 | -9.169486 | -9.169486 | -9.38730 | 1.0000001 | 0.977 |

Mesh ladder (stepped dies, f_wafer = 0.0198 after edge exclusion):

| case | nr x nt | bow (um) | change | NASTRAN s |
|------|---------|---------:|-------:|----------:|
| M1 | 6 x 24 | -556.035 | | 0.2 |
| M2 | 12 x 48 | -560.103 | -4.07 | 1.0 |
| M3 | 24 x 96 | -560.629 | -0.53 | 10 |
| M4 | 48 x 192 | -560.705 | -0.076 | 135 |
| T4 (tile map) | 48 x 192 | -561.257 | +0.10% vs M4 | |

- The observed order is 2.8 and the Richardson extrapolate is -560.718 um, so M4 is within 0.002%.
- The stepped-die bow is 0.951 of the uniform-f_die bow and 1.082 of the uniform-f_wafer bow. The
  TSV-free edge band bends less, but the dies near the centre carry more of the curvature.

## Model and limits

See the `exec waferwarp` section of `user_guide.md`.

NASTRAN-95's CTRIA3 stress recovery under a TEMPD thermal load is off by a constant. The 1995 F77
build (`build/orig/nastrn_orig`) shows the same offset, so the port did not introduce it. The
CQUAD4 stresses match laminate theory to 6 digits, and the displacements are unaffected.
`exec waferwarp` therefore skips the centre CTRIA3 fan when it reports stresses.
