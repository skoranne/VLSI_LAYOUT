## MW4x4, GB10 (MAGPARSER 165d088, hierarchical)

| operation | davinci | magparser | areas |
|---|---:|---:|---|
| li1_and_met1 | 16.03 | 49.85 |  |
| met1_xor_met2 | > 780 | 75.78 |  |
| met1_not_met2 | 41.76 | 45.46 |  |
| via_not_met1 | 85.31 | 4.70 |  |
| met1_grow_0p1 | 27.25 | 85.99 f |  |
| li1_shrink_0p05 | mem | 373.86 f |  |
| via_overlapping_met1 | 49.61 | 9.08 |  |
| met1_overlapping_via | 13.09 | 31.80 |  |
| li1_notinteracting_met1 | mem | 46.86 |  |
| li1_width_0p17 | mem | 12.84 |  |
| met1_width_0p14 | mem | 22.29 |  |
| met1_space_0p14 | mem | 46.10 |  |
| met1_encl_via_0p055 | mem | 27.26 |  |
| met1_space_0p20 | mem | 64.88 |  |
| met1_area_lt_0p083 | 72.82 | 24.70 |  |
| li1_rectangles | mem | 13.34 |  |

| group | ops | davinci | magparser |
|---|---:|---:|---:|
| boolean | 3 | 143.1 | 100.0 |
| sizing | 1 | 27.2 | 86.0 |
| selector | 2 | 62.7 | 40.9 |
| distance | 0 | 0.0 | 0.0 |
| predicate | 1 | 72.8 | 24.7 |
| all, operations only | 7 | 305.9 | 251.6 |
| load (open + read layers) | | 3.3 | 23.4 |
| merge of the layers (Davinci, before the operations of a restarted run) | | 598.8 | |
| peak memory, GiB | | 20.1 | 19.2 |

Davinci stopped at the time or memory limit: met1_xor_met2, li1_shrink_0p05, li1_notinteracting_met1, li1_width_0p17, met1_width_0p14, met1_space_0p14, met1_encl_via_0p055, met1_space_0p20, li1_rectangles.
