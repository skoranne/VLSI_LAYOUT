# `exec antenna` regression: sky130 antenna rules, plasma-induced damage (PID), repair

```sh
cd src && make -f Makefile.ifx all
python3 regress/antenna/run_antenna.py               # ~1 min with the KLayout cross-check (podman)
python3 regress/antenna/run_antenna.py --no-klayout  # MAGPARSER only, a few seconds
python3 regress/antenna/run_antenna.py --magic       # also print magic antennacheck (informational)
```

Outputs go to `regress/antenna/out/` (git-ignored). The script exits 0 when every check passes.

| file | role |
|---|---|
| `gen_antenna_layout.py` | writes the sky130 test GDS (cell `antenna_test`), a JSON file with every net's shapes, and (`--repair CSV OUT.gds`) applies MAGPARSER's repair edits |
| `antenna.ctr.in` | five `exec antenna` runs: reference recipe with repair (`assert_violations=0`), rf bias 10/15/35 W, uniform plasma |
| `run_antenna.py` | driver and checks |
| `antenna_klayout.drc` | independent KLayout `antenna_check` deck with the same sky130 partial rules |

## Test layout

Each case is an nfet with W = 0.42 µm and L = 0.15 µm (gate area 0.063 µm²) and a poly pad, licon, li1, mcon and met1 pad. The cases sit in rows 14 µm apart.

| case | antenna | expected |
|---|---|---|
| A | met1 line 50 µm × 0.14 µm | met1 ratio 580.34 > 400 |
| B | A plus a diode (diff 0.69 × 0.63 = 0.4347 µm², sky130_fd_sc_hd__diode_2) | limit 400 + 2200·0.4347 = 1356.3, passes |
| C | met2 line 200 µm through via | met2 ratio 2294.63 > 400 |
| D | met1 line 5 µm | passes |
| E | poly line 30 µm | poly ratio 181.2 > 50 |
| F | li1 line 40 µm | li1 ratio 129.14 > 75 |
| G | A, but the line drives two gates | ratio 293.83, passes |
| H | 8 mcons | mcon ratio 3.670 > 3 |
| I | A plus the drain diffusion of a driver nfet | limit 792.7, passes |
| J | A on a thick-oxide (hvi 75/20) device | same rule violation as A; physics D 56× smaller |

## Checks

- **Ratios.** Every case's ratio is computed by hand from the drawn shapes (gdstk union, perimeter × thickness / gate area) and matches MAGPARSER's ratio to all 8 printed digits.
- **Verdicts.** The rule violations are exactly A, C, E, F, H and J. B's diode area and limit are checked.
- **Physics.** The charging balance is re-solved independently (Python bisection) for all 106 (net, stage) records across every pass. The script solves

  A_X J_c (1 − e^((V−V_oc)/T_e)) = A_g J_FN(V/t_ox) + A_d J_D(V)

  Potentials agree to < 1 µV and charges to < 1e-5. The script also checks:
  - the reference node: met1 ratio 400 gives V_ref = 4.3833 V;
  - Q_crit = J_FN(V_ref)·t_oe;
  - the damage index D = Σ_stage Q / Q_crit.
- **Thesis calibration (Zhong 2001, Table 4.1).**
  - Samples #2, #3 and #5 are reproduced exactly (they define the fit).
  - Sample #4 is a prediction: D_it is 2.65e11 against 2.4e11 measured (+10 %), and δV_fb is −0.539 V against −0.570 V measured.
  - The blanket D_it ordering 0 W > 35 W > 10 W > 15 W matches the measurements.
  - The ion-bombardment term appears only above 166 eV, i.e. at 35 W.
- **Trends.**
  - Antenna charging damage falls with rf bias: D(A) is 1.476, 0.738, 0.447 and 0.252 at 0, 10, 15 and 35 W. This follows eqs. 4.1/4.2, which suppress the electron flux.
  - Thick oxide (J) gives D = 0.026, against 1.476 for thin oxide (A) at the same ratio.
  - Max D grows from the wafer centre to the edge (1.16 → 5.63). With a uniform plasma it is flat.
- **Repair.** One pass leaves 0 violations, and every repaired net's D drops. Edits by case:
  - E: poly→li1 jumper;
  - C: met2→met3 jumper (it would need 2 diodes, over `maxdiodes=1`);
  - A, F, H, J: one diode_2 each.
- **KLayout cross-check** (`antenna_klayout.drc`, KLayout 0.30.11):
  - KLayout flags the same six cases (A, C, E, F, H, J), and its ratios equal MAGPARSER's (worst relative difference 2.2e-8).
  - KLayout reports the repaired GDS clean.
- **magic 8.3.681 antennacheck** (sky130A tech, `--magic`, informational):
  - met1/met2 agree: A and J are 580.80 > 400 and C is 2294.99 > 400. The 0.08 % difference comes from magic's half-lambda grid on the line end.
  - B, D, G and I pass, as expected.
  - On the li1 and contact planes, magic's results differ from the tech-file rules:
    - E (poly 181 > 50) is not reported;
    - F is reported on plane `locali` as 691.2 > 400;
    - H is reported on `locali contact` as 428.1 > 400.

    The limit of 400 and the ratios do not match the li (75) and mcon (3) rules in `sky130A.tech`. This looks like magic using the metal rule/accumulation for the local-interconnect planes. It is not investigated further. KLayout and the hand values agree with MAGPARSER.
  - magic reports the repaired GDS clean.
