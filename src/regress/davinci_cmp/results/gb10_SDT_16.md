## SDT_16, GB10 (MAGPARSER 165d088)

| operation | davinci | magparser | magparser-flat | areas |
|---|---:|---:|---:|---|
| li1_and_met1 | 15.99 | 7.37 | 0.66 f | equal |
| li1_or_met1 | > 240 | 1.58 | 0.20 f | n/a |
| li1_xor_met1 | 151.27 | 10.49 | 0.23 f | equal |
| li1_not_met1 | 15.83 | 3.53 | 0.11 f | equal |
| met1_and_met2 | 31.64 | 3.20 | 0.04 f | equal |
| met1_or_met2 | 210.49 | 1.31 | 0.08 f | equal |
| met1_xor_met2 | 109.30 | 5.86 | 0.18 f | equal |
| met1_not_met2 | 25.36 | 4.21 | 0.10 f | equal |
| met2_and_met3 | 0.19 | 0.39 | 0.01 f | equal |
| met2_or_met3 | 44.13 | 0.55 | 0.21 f | equal |
| met2_xor_met3 | 9.23 | 0.74 | 0.39 f | equal |
| met2_not_met3 | 0.28 | 0.47 | 0.03 f | equal |
| via_not_met1 | 0.17 | 0.33 | 0.00 f | equal |
| mcon_not_li1 | 4.84 | 0.42 | 0.02 f | equal |
| via_and_met2 | 0.13 | 0.28 | 0.00 f | equal |
| met1_grow_0p1 | 4.39 | 0.25 f | 0.14 f | equal |
| met1_shrink_0p05 | 0.34 | 0.75 f | 0.40 f | equal |
| met2_grow_0p1 | 0.89 | 0.34 f | 0.19 f | equal |
| li1_shrink_0p05 | 1.55 | 1.26 f | 0.82 f | equal |
| via_overlapping_met1 | 0.09 | 0.61 | 0.37 f | equal |
| via_inside_met1 | 0.83 | 0.41 | 0.36 f | equal |
| via_notinteracting_met2 | 0.43 | 0.17 | 0.71 f | equal |
| met1_overlapping_via | 0.07 | 2.18 | 0.79 f | equal |
| met2_overlapping_via | 0.04 | 0.76 | 1.33 f | equal |
| li1_notinteracting_met1 | 1.06 | 3.58 | 6.18 f | equal |
| li1_width_0p17 | 0.59 | 1.36 | 11.53 f |  |
| li1_space_0p17 | 0.41 | 3.55 | 11.68 f |  |
| met1_width_0p14 | 0.17 | 1.38 | 2.07 f |  |
| met1_space_0p14 | 0.18 | 3.06 | 1.98 f |  |
| met2_width_0p14 | 0.10 | 0.25 | 0.46 f |  |
| met2_space_0p14 | 0.10 | 0.70 | 0.41 f |  |
| met3_width_0p30 | 0.01 | 0.04 | 0.02 f |  |
| met3_space_0p30 | 0.01 | 0.09 | 0.03 f |  |
| met1_encl_via_0p055 | 0.30 | 1.62 | 4.33 f |  |
| met2_encl_via_0p055 | 0.22 | 0.35 | 1.46 f |  |
| met1_width_0p20 | 0.25 | 1.62 | 9.48 f |  |
| met1_space_0p20 | 0.28 | 3.68 | 3.79 f |  |
| met2_space_0p20 | 0.11 | 0.83 | 0.45 f |  |
| met1_area_lt_0p083 | 0.01 | 1.35 | 1.01 f | equal |
| met2_area_lt_0p0676 | 0.01 | 0.37 | 0.73 f | equal |
| li1_rectangles | 0.04 | 1.40 | 6.21 f | equal |

| group | ops | davinci | magparser | magparser-flat |
|---|---:|---:|---:|---:|
| boolean | 14 | 618.9 | 39.1 | 2.1 |
| sizing | 4 | 7.2 | 2.6 | 1.6 |
| selector | 6 | 2.5 | 7.7 | 9.7 |
| distance | 13 | 2.7 | 18.5 | 47.7 |
| predicate | 3 | 0.1 | 3.1 | 7.9 |
| all, operations only | 40 | 631.3 | 71.1 | 69.0 |
| load (open + read layers) | | 0.6 | 1.0 | 1.3 |
| merge of the layers (Davinci, before the operations of a restarted run) | | 5.5 | | |
| peak memory, GiB | | 5.5 | 0.7 | 0.7 |

Davinci stopped at the time or memory limit: li1_or_met1.
