## MICROWATT, GB10 (MAGPARSER 165d088)

| operation | davinci | magparser | magparser-flat | areas |
|---|---:|---:|---:|---|
| li1_and_met1 | 20.07 | 29.34 | 3.59 f | equal |
| li1_or_met1 | > 300 | 8.23 | 0.99 f |  |
| li1_xor_met1 | > 300 | 39.42 | 1.66 f |  |
| li1_not_met1 | 73.25 | 18.63 | 0.83 f | equal |
| met1_and_met2 | 66.77 | 18.30 | 0.68 f | equal |
| met1_or_met2 | > 300 | 8.54 | 0.88 f |  |
| met1_xor_met2 | > 300 | 46.22 | 1.65 f |  |
| met1_not_met2 | 124.89 | 27.86 | 1.14 f | equal |
| met2_and_met3 | 5.65 | 6.34 | 0.49 f | equal |
| met2_or_met3 | > 300 | 3.04 | 0.60 f |  |
| met2_xor_met3 | > 300 | 17.20 | 0.78 f |  |
| met2_not_met3 | 4.80 | 9.47 | 0.44 f | equal |
| via_not_met1 | 0.86 | 1.64 | 0.05 f | equal |
| mcon_not_li1 | 30.54 | 1.75 | 0.16 f | equal |
| via_and_met2 | 0.67 | 1.41 | 0.05 f | equal |
| met1_grow_0p1 | 25.58 | 0.79 f | 0.98 f |  |
| met1_shrink_0p05 | 2.35 | 3.51 f | 4.02 f | equal |
| met2_grow_0p1 | 11.42 | 0.39 f | 0.59 f | equal |
| li1_shrink_0p05 | 7.46 | 7.78 f | 7.75 f | equal |
| via_overlapping_met1 | 0.51 | 2.34 | 12.73 f | equal |
| via_inside_met1 | 4.46 | 2.46 | 13.11 f | equal |
| via_notinteracting_met2 | 1.18 | 0.94 | 11.58 f | equal |
| met1_overlapping_via | 0.43 | 15.08 | 27.16 f | equal |
| met2_overlapping_via | 0.20 | 3.29 | 21.11 f | equal |
| li1_notinteracting_met1 | 7.87 | 14.99 | 87.32 f | equal |
| li1_width_0p17 | 2.53 | 4.89 | 110.91 f |  |
| li1_space_0p17 | 2.25 | 13.28 | 106.90 f |  |
| met1_width_0p14 | 1.03 | 7.79 | 35.94 f |  |
| met1_space_0p14 | 1.03 | 15.02 | ? |  |
| met2_width_0p14 | 0.47 | 1.36 | ? |  |
| met2_space_0p14 | 0.46 | 3.83 | ? |  |
| met3_width_0p30 | 0.12 | 0.81 | ? |  |
| met3_space_0p30 | 0.11 | 1.06 | ? |  |
| met1_encl_via_0p055 | 1.29 | 7.82 | ? |  |
| met2_encl_via_0p055 | 0.92 | 1.93 | ? |  |
| met1_width_0p20 | 1.46 | 9.99 | ? |  |
| met1_space_0p20 | 1.78 | 24.19 | ? |  |
| met2_space_0p20 | 0.69 | 4.61 | ? |  |
| met1_area_lt_0p083 | 0.16 | 8.79 | ? | equal |
| met2_area_lt_0p0676 | 0.09 | 1.89 | ? | equal |
| li1_rectangles | 0.69 | 7.12 | ? | equal |

| group | ops | davinci | magparser | magparser-flat |
|---|---:|---:|---:|---:|
| boolean | 9 | 327.5 | 114.7 | 7.4 |
| sizing | 4 | 46.8 | 12.5 | 13.3 |
| selector | 6 | 14.7 | 39.1 | 173.0 |
| distance | 3 | 5.8 | 26.0 | 253.8 |
| predicate | 0 | 0.0 | 0.0 | 0.0 |
| all, operations only | 22 | 394.8 | 192.3 | 447.5 |
| load (open + read layers) | | 3.0 | 3.2 | 4.9 |
| merge of the layers (Davinci, before the operations of a restarted run) | | 21.9 | | |
| peak memory, GiB | | 8.0 | 1.5 | 44.5 |

Davinci stopped at the time or memory limit: li1_or_met1, li1_xor_met1, met1_or_met2, met1_xor_met2, met2_or_met3, met2_xor_met3.
