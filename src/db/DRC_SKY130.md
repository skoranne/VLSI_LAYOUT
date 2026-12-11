# sky130 periphery BEOL DRC (`exec drc`, `db_drc`)

The engine is `src/db/drc_engine.cpp` (C API, loader, rule dispatch, reports). The geometric checks
are in `drc_checks.cpp`, behind the interface `drc_checks.hpp`. MAGPARSER reaches the engine through
`src/drc_sky130.f90` (`exec drc`).

The goal is to report exactly what the open_pdks deck `sky130A_mr.drc` reports, run with
`beol=true feol=false offgrid=true floating_metal=false seal=false`: the same rule IDs, the same
per-rule counts and the same marker edge pairs. This is checked black-box against KLayout by
`src/regress/drc/run_drc.py`. The behavioural specification of each check is in
`SPEC_edge_checks.md`.

`areaid_ce` (81:2) relaxations are not modelled. A warning is printed when that layer is present.

| rule | check | source (PDK page/rule; deck line) |
|---|---|---|
| `li.1` | li width < 0.17 (euclidian) | pdk p035 li.1 0.170; deck 893 |
| `li.3` | li spacing < 0.17 (euclidian, incl. notch) | pdk p035 li.3 0.170; deck 897 |
| `li.5` | li enclosure of licon < 0.08 on two adjacent sides (projection) | pdk p035 li.5 0.080; deck 902-908 |
| `li.6` | li area < 0.0561 um2 | pdk p035 li.6 0.0561; deck 911 |
| `ct.1` | mcon not rectangular | pdk p035 ct.1; deck 948 |
| `ct.1_a` | mcon width < 0.17 | pdk p035 ct.1 0.170; deck 953 |
| `ct.1_b` | mcon edge length > 0.17 | pdk p035 ct.1 0.170; deck 957 |
| `ct.2` | mcon spacing < 0.19 | pdk p035 ct.2 0.190; deck 961 |
| `ct.4` | mcon not covered by li | pdk p035 ct.4 0.000; deck 975 |
| `m1.1` | met1 width < 0.14 | pdk p038 m1.1 0.140; deck 981 |
| `m1.2` | met1 spacing < 0.14 (non-huge edges) | pdk p038 m1.2 0.140; deck 986 |
| `m1.3ab` | huge met1 (>= 3 um) spacing < 0.28 | pdk p038 m1.3a/b 0.280; deck 991-994 |
| `791_m1.4` | met1 enclosure of mcon < 0.03 (euclidian) | pdk p038 m1.4 0.030; deck 1007 |
| `m1.4` | mcon not covered by met1 | pdk p038 m1.4; deck 1011 |
| `m1.5` | met1 enclosure of mcon < 0.06 on two adjacent sides (projection) | pdk p038 m1.5 0.060; deck 1049-1058 |
| `m1.6` | met1 area < 0.083 um2 | pdk p038 m1.6 0.083; deck 1033 |
| `m1.7` | met1 hole area < 0.14 um2 | pdk p038 m1.7 0.140; deck 1035 |
| `via.1a` | via not rectangular | pdk p039 via.1a; deck 1077 |
| `via.1a_a` | via width < 0.15 | pdk p039 via.1a 0.150; deck 1081 |
| `via.1a_b` | via edge length > 0.15 | pdk p039 via.1a 0.150; deck 1086 |
| `via.2` | via spacing < 0.17 | pdk p039 via.2 0.170; deck 1091 |
| `via.4a` | met1 enclosure of 0.15 via < 0.055 (euclidian) | pdk p039 via.4a 0.055; deck 1111 |
| `via.4a_a` | 0.15 via edges not covered by met1 | pdk p039 via.4a; deck 1115 |
| `via.5a` | met1 enclosure of 0.15 via < 0.085 on two adjacent sides | pdk p039 via.5a 0.085; deck 1121-1131 |
| `m2.1` | met2 width < 0.14 | pdk p040 m2.1 0.140; deck 1137 |
| `m2.2` | met2 spacing < 0.14 (non-huge edges) | pdk p040 m2.2 0.140; deck 1144 |
| `m2.3ab` | huge met2 spacing < 0.28 | pdk p040 m2.3a/b 0.280; deck 1149-1152 |
| `m2.4` | met2 enclosure of via < 0.055 (euclidian) | pdk p040 m2.4 0.055; deck 1166 |
| `m2.4_a` | via not covered by met2 | pdk p040 m2.4; deck 1170 |
| `m2.5` | met2 enclosure of via < 0.085 on two adjacent sides | pdk p040 m2.5 0.085; deck 1178-1186 |
| `m2.6` | met2 area < 0.0676 um2 | pdk p040 m2.6 0.0676; deck 1154 |
| `m2.7` | met2 hole area < 0.14 um2 | pdk p040 m2.7 0.140; deck 1155 |
| `via2.1a` | via2 not rectangular | pdk p041 via2.1a; deck 1203 |
| `via2.1a_a` | via2 width < 0.2 | pdk p041 via2.1a 0.200; deck 1207 |
| `via2.1a_b` | via2 edge length > 0.2 | pdk p041 via2.1a 0.200; deck 1211 |
| `via2.2` | via2 spacing < 0.2 | pdk p041 via2.2 0.200; deck 1215 |
| `via2.4` | met2 enclosure of via2 < 0.04 (euclidian) | pdk p041 via2.4 0.040; deck 1236 |
| `via2.4_a` | via2 not covered by met2 | pdk p041 via2.4; deck 1240 |
| `via2.5` | met2 enclosure of via2 < 0.085 on two adjacent sides | pdk p041 via2.5 0.085; deck 1242-1248 |
| `m3.1` | met3 width < 0.3 | pdk p042 m3.1 0.300; deck 1254 |
| `m3.2` | met3 spacing < 0.3 (non-huge edges) | pdk p042 m3.2 0.300; deck 1260 |
| `m3.3cd` | huge met3 spacing < 0.4 | pdk p042 m3.3c/d 0.400; deck 1265-1268 |
| `m3.4` | met3 enclosure of via2 < 0.065 (euclidian) | pdk p042 m3.4 0.065; deck 1276 |
| `m3.4_a` | via2 not covered by met3 | pdk p042 m3.4; deck 1280 |
| `m3.6` | met3 area < 0.24 um2 | pdk p042 m3.6 0.240; deck 1282 |
| `m3.7` | met3 hole area < 0.2 um2 | deck 1283 (0.2) |
| `via3.1` | via3 not rectangular | pdk p042 via3.1; deck 1300 |
| `via3.1_a` | via3 width < 0.2 | pdk p042 via3.1 0.200; deck 1304 |
| `via3.1_b` | via3 edge length > 0.2 | pdk p042 via3.1 0.200; deck 1308 |
| `via3.2` | via3 spacing < 0.2 | pdk p042 via3.2 0.200; deck 1313 |
| `via3.4` | met3 enclosure of via3 < 0.06 (euclidian) | pdk p042 via3.4 0.060; deck 1317 |
| `via3.4_a` | via3 not covered by met3 | pdk p042 via3.4; deck 1321 |
| `via3.5` | met3 enclosure of via3 < 0.09 on two adjacent sides | pdk p042 via3.5 0.090; deck 1326-1333 |
| `m4.1` | met4 width < 0.3 | pdk p044 m4.1 0.300; deck 1340 |
| `m4.2` | met4 spacing < 0.3 (non-huge edges) | pdk p044 m4.2 0.300; deck 1346 |
| `m4.5ab` | huge met4 spacing < 0.4 | pdk p044 m4.5a/b 0.400; deck 1353-1356 |
| `m4.3` | met4 enclosure of via3 < 0.065 (euclidian) | pdk p044 m4.3 0.065; deck 1364 |
| `m4.3_a` | via3 not covered by met4 | pdk p044 m4.3; deck 1368 |
| `m4.4a` | met4 area < 0.24 um2 | pdk p044 m4.4a 0.240; deck 1351 |
| `m4.7` | met4 hole area < 0.2 um2 | deck 1370 (0.2) |
| `via4.1` | via4 not rectangular | pdk p044 via4.1; deck 1387 |
| `via4.1_a` | via4 width < 0.8 | pdk p044 via4.1 0.800; deck 1391 |
| `via4.1_b` | via4 edge length > 0.8 | pdk p044 via4.1 0.800; deck 1395 |
| `via4.2` | via4 spacing < 0.8 | pdk p044 via4.2 0.800; deck 1400 |
| `via4.4` | met4 enclosure of via4 < 0.19 (euclidian) | pdk p044 via4.4 0.190; deck 1419 |
| `via4.4_a` | via4 not covered by met4 | pdk p044 via4.4; deck 1422 |
| `m5.1` | met5 width < 1.6 | pdk p044 m5.1 1.600; deck 1428 |
| `m5.2` | met5 spacing < 1.6 | pdk p044 m5.2 1.600; deck 1430 |
| `m5.3` | met5 enclosure of via4 < 0.31 (euclidian) | pdk p044 m5.3 0.310; deck 1432 |
| `m5.3_a` | via4 not covered by met5 | pdk p044 m5.3; deck 1436 |
| `m5.4` | met5 area < 4.0 um2 | pdk p044 m5.4 4.000; deck 1443 |
| `m5.7` | met5 hole area < 0.14 um2 | deck 1444 (0.14) |
| `licon_OFFGRID` | licon vertex off the 0.005 um grid | pdk x.1b; deck 1553 |
| `li_OFFGRID` | li vertex off the 0.005 um grid | pdk x.1b; deck 1557 |
| `ct_OFFGRID` | mcon vertex off grid | pdk x.1b; deck 1559 |
| `m1_OFFGRID` | met1 vertex off grid | pdk x.1b; deck 1563 |
| `via_OFFGRID` | via vertex off grid | pdk x.1b; deck 1565 |
| `m2_OFFGRID` | met2 vertex off grid | pdk x.1b; deck 1567 |
| `via2_OFFGRID` | via2 vertex off grid | pdk x.1b; deck 1569 |
| `m3_OFFGRID` | met3 vertex off grid | pdk x.1b; deck 1571 |
| `via3_OFFGRID` | via3 vertex off grid | pdk x.1b; deck 1573 |
| `m4_OFFGRID` | met4 vertex off grid | pdk x.1b; deck 1577 |
| `via4_OFFGRID` | via4 vertex off grid | pdk x.1b; deck 1579 |
| `m5_OFFGRID` | met5 vertex off grid | pdk x.1b; deck 1581 |
