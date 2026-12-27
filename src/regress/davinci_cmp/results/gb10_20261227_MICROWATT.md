## MICROWATT, GB10 (MAGPARSER 90f621c)

| operation | davinci | magparser | areas |
|---|---:|---:|---|
| li1_and_met1 | 20.07 | 0.64 | equal |
| li1_or_met1 | > 300 | 0.21 | n/a |
| li1_xor_met1 | > 300 | 0.34 | n/a |
| li1_not_met1 | 73.25 | 0.18 | equal |
| met1_and_met2 | 66.77 | 0.15 | equal |
| met1_or_met2 | > 300 | 0.13 | n/a |
| met1_xor_met2 | > 300 | 0.26 | n/a |
| met1_not_met2 | 124.89 | 0.15 | equal |
| met2_and_met3 | 5.65 | 0.07 | equal |
| met2_or_met3 | > 300 | 0.06 | n/a |
| met2_xor_met3 | > 300 | 0.10 | n/a |
| met2_not_met3 | 4.80 | 0.05 | equal |
| via_not_met1 | 0.86 | 0.04 | equal |
| mcon_not_li1 | 30.54 | 0.21 | equal |
| via_and_met2 | 0.67 | 0.01 | equal |
| met1_grow_0p1 | 25.58 | 0.03 | n/a |
| met1_shrink_0p05 | 2.35 | 0.03 | equal |
| met2_grow_0p1 | 11.42 | 0.01 | equal |
| li1_shrink_0p05 | 7.46 | 0.10 | equal |
| via_overlapping_met1 | 0.51 | 0.01 | equal |
| via_inside_met1 | 4.46 | 0.01 | equal |
| via_notinteracting_met2 | 1.18 | 0.01 | equal |
| met1_overlapping_via | 0.43 | 0.03 | equal |
| met2_overlapping_via | 0.20 | 0.01 | equal |
| li1_notinteracting_met1 | 7.87 | 0.05 | equal |
| li1_width_0p17 | 2.53 | 0.04 |  |
| li1_space_0p17 | 2.25 | 0.09 |  |
| met1_width_0p14 | 1.03 | 0.01 |  |
| met1_space_0p14 | 1.03 | 0.04 |  |
| met2_width_0p14 | 0.47 | 0.01 |  |
| met2_space_0p14 | 0.46 | 0.01 |  |
| met3_width_0p30 | 0.12 | 0.00 |  |
| met3_space_0p30 | 0.11 | 0.01 |  |
| met1_encl_via_0p055 | 1.29 | 0.02 |  |
| met2_encl_via_0p055 | 0.92 | 0.01 |  |
| met1_width_0p20 | 1.46 | 0.03 |  |
| met1_space_0p20 | 1.78 | 0.09 |  |
| met2_space_0p20 | 0.69 | 0.03 |  |
| met1_area_lt_0p083 | 0.16 | 0.01 | equal |
| met2_area_lt_0p0676 | 0.09 | 0.01 | equal |
| li1_rectangles | 0.69 | 0.02 | equal |

| group | ops | davinci | magparser |
|---|---:|---:|---:|
| boolean | 9 | 327.5 | 1.5 |
| sizing | 4 | 46.8 | 0.2 |
| selector | 6 | 14.7 | 0.1 |
| distance | 13 | 14.1 | 0.4 |
| predicate | 3 | 0.9 | 0.0 |
| all, operations only | 35 | 404.0 | 2.2 |
| load (open + read layers) | | 3.0 | 0.8 |
| merge of the layers (Davinci, before the operations of a restarted run) | | 21.9 | |
| peak memory, GiB | | 8.0 | 2.1 |

Davinci stopped at the time or memory limit: li1_or_met1, li1_xor_met1, met1_or_met2, met1_xor_met2, met2_or_met3, met2_xor_met3.
