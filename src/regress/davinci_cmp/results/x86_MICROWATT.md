## MICROWATT, x86-64 (MAGPARSER a915dc8 + DimFlat fix)

| operation | davinci | magparser | magparser-flat | areas |
|---|---:|---:|---:|---|
| li1_and_met1 | 18.96 | 66.04 | 6.34 f |  |
| li1_or_met1 | > 300 | 15.59 | 0.73 f |  |
| li1_xor_met1 | > 300 | 61.69 | 1.36 f |  |
| li1_not_met1 | 46.02 | 28.74 | 2.34 f |  |
| met1_and_met2 | 38.87 | 36.35 | 1.90 f |  |
| met1_or_met2 | > 300 | 14.48 | 0.45 f |  |
| met1_xor_met2 | > 300 | 101.05 | 1.07 f |  |
| met1_not_met2 | 62.75 | 51.88 | 2.12 f |  |
| met2_and_met3 | 3.41 | 7.62 | 0.60 f |  |
| met2_or_met3 | > 300 | 3.68 | 0.17 f |  |
| met2_xor_met3 | > 300 | 21.80 | 0.34 f |  |
| met2_not_met3 | 3.70 | 11.79 | 0.63 f |  |
| via_not_met1 | 1.41 | 1.33 | 0.08 f |  |
| mcon_not_li1 | 56.19 | 1.33 | 0.43 f |  |
| via_and_met2 | 1.07 | 1.76 | 0.17 f |  |
| met1_grow_0p1 | 35.82 | 1.10 f | 0.93 f |  |
| met1_shrink_0p05 | 2.63 | 2.93 f | 1.50 f |  |
| met2_grow_0p1 | 39.05 | 0.59 f | 0.62 f |  |
| li1_shrink_0p05 | 10.16 | 5.96 f | 3.22 f |  |
| via_overlapping_met1 | 0.95 | 2.50 | 25.03 f |  |
| via_inside_met1 | 5.29 | 2.32 | 25.00 f |  |
| via_notinteracting_met2 | 2.39 | 0.81 | 16.51 f |  |
| met1_overlapping_via | 0.68 | 12.62 | 92.06 f |  |
| met2_overlapping_via | 0.36 | 4.18 | 31.09 f |  |
| li1_notinteracting_met1 | 29.08 | 10.52 | 319.65 f |  |
| li1_width_0p17 | 2.43 | 3.72 | 204.20 f |  |
| li1_space_0p17 | 7.03 | 8.22 | 207.49 f |  |
| met1_width_0p14 | 0.65 | 5.73 | 65.23 f |  |
| met1_space_0p14 | 1.06 | 9.80 | 68.03 f |  |
| met2_width_0p14 | 0.32 | 1.37 | 11.57 f |  |
| met2_space_0p14 | 0.58 | 2.40 | 11.07 f |  |
| met3_width_0p30 | 0.07 | 2.15 | 3.96 f |  |
| met3_space_0p30 | 0.13 | 2.41 | 3.83 f |  |
| met1_encl_via_0p055 | 0.95 | 6.25 | 184.31 f |  |
| met2_encl_via_0p055 | 0.59 | 1.82 | 40.92 f |  |
| met1_width_0p20 | 0.86 | 8.96 | ? |  |
| met1_space_0p20 | 1.60 | 20.56 | ? |  |
| met2_space_0p20 | 0.67 | 2.80 | ? |  |
| met1_area_lt_0p083 | 0.20 | 5.92 | ? |  |
| met2_area_lt_0p0676 | 0.12 | 1.26 | ? |  |
| li1_rectangles | 1.11 | 4.22 | ? |  |

| group | ops | davinci | magparser | magparser-flat |
|---|---:|---:|---:|---:|
| boolean | 9 | 232.4 | 206.8 | 14.6 |
| sizing | 4 | 87.7 | 10.6 | 6.3 |
| selector | 6 | 38.7 | 32.9 | 509.3 |
| distance | 10 | 13.8 | 43.9 | 800.6 |
| predicate | 0 | 0.0 | 0.0 | 0.0 |
| all, operations only | 29 | 372.6 | 294.2 | 1330.8 |
| load (open + read layers) | | 5.0 | 5.2 | 5.0 |
| merge of the layers (Davinci, before the operations of a restarted run) | | 20.9 | | |
| MAGPARSER run stopped by the memory watchdog | | |  | stopped at 41.1 GiB resident, 22.1 GiB available |
| peak memory, GiB | | 8.2 | 6.3 | 41.1 |

Davinci stopped at the time or memory limit: li1_or_met1, li1_xor_met1, met1_or_met2, met1_xor_met2, met2_or_met3, met2_xor_met3.
