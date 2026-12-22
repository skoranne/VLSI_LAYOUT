# Virtual multi-column multibeam mask writer

A parameterised, **hypothetical** multi-column raster multibeam e-beam mask writer, with its full
data path run on a real SKY130 met1 layer (68/20) stepped onto a 6-inch (6025) mask, and the
physics behind it: electron scattering in an EUV blank (and a Cr/quartz alternative) at 50 keV
and 5 keV, shot noise, beamlet non-uniformity, resist heating, plate heating and placement,
in-column sensors, and three proximity-effect corrections (rules, iterative MC forward imaging,
and a U-Net surrogate).  The machine is not a real product.  Its two presets use public
order-of-magnitude numbers for the MAPPER class (5 keV, massively parallel) and the IMS/NuFlare
MBMW class (50 keV).  Every other number is an assumption, listed under "Assumed numbers".

All numbers quoted below come from `results/*/summary.txt` (and `summary.toml`), which the drivers
regenerate.

## Layout

| file | content |
|---|---|
| `EbeamWriter.jl` | module: includes the files below |
| `mc.jl` | Joy-Luo single-scattering MC in a layered blank: radial resist deposit split forward / short-range / long-range backscatter, depth profile, BSE |
| `psf.jl` | 3-Gaussian PSF fit, exact-area kernel tabulation, multi-scale exposure (fine short kernel + coarse long kernel + context + fog), resist blur |
| `layout.jl`, `union_rects.jl` | rectangle store with bucket index, exact pixel coverage, die/plate density maps; exact union of overlapping rectangles into disjoint slabs |
| `machine.jl` | machine presets, plate and die stepping, hex column lattice, frame assignment, stage/data/current limits, write time, VSB time |
| `metrics.jl` | edge samples, EPE, CD pairs, PV band, edge slope, analytic LER |
| `pec.jl` | (a) rule engine, (b) iterative MC-forward PEC, window context, direct-transport MC image (independent check) |
| `surrogate.jl` | (c) U-Net (Flux), training and inference (not in the module) |
| `noise.jl` | Poisson electrons per pixel per pass, beamlet gain maps, placement noise, analytic latent variance, LER from realisations |
| `thermal.jl` | moving heat source (Rosenthal, transient Green's function), field temperature, thermoelastic displacement, plate transient, placement residual, throttle schedule |
| `sensor.jl` | BSE/SE signal model, fundamental correctable fraction, multi-pass feed-forward, lock-in calibration |
| `run_plate.jl` | full plate pipeline + VSB comparison + fog + thermal verdict and throttle schedule |
| `run_physics.jl` | PSF table, GEANT4 comparison, noise/LER, sensors |
| `run_pec.jl` | PEC comparison on the representative frames, U-Net training, independent MC check |
| `make_plots.jl` | figures to `results/plots/` |
| `g4/g4_ebeam_psf.cc`, `g4/run_g4.sh` | GEANT4 11.2.2 reference app (same stacks and bins) |
| `tools/dump_layer_gdstk.py`, `tools/extract_met1.rb`, `tools/make_fixture.jl` | layer extraction (gdstk; KLayout alternative), fixture clipping |
| `test_ebeamwriter.jl`, `mutations.jl`, `regress_ebeamwriter.jl` + `golden.toml`, `run_ebeamwriter.sh`, `legacy/check_legacy_tools.sh` | tests |

## Input

The design is `NV_NVDLA_rubik` (OpenROAD-style routed SKY130, 318k components, 2.50 x 2.50 mm, met1
68/20 at 1 nm dbu).  It is on spark at
`/scratch1/skoranne/LARGE_DESIGNS/or_out_rubik/out/NV_NVDLA_rubik_skywater130_util60/NV_NVDLA_rubik.oas`.
The mpw-007 slot named in AGENTS.md is not on spark, so this design stands in for it.

```sh
python3 tools/dump_layer_gdstk.py NV_NVDLA_rubik.oas data/rubik_met1.raw 68 20   # 4.2M polygons -> 6.25M rects, ~4 min
julia -t 8 --project=. union_rects.jl data/rubik_met1.raw data/rubik_met1.rects 5  # exact union: 7.30M disjoint slabs, 7 s
```

The union has an area of 2.1517 mm², a met1 density of 0.3438, and 4.46 m of vertical edge.
`data/` is gitignored (117 MB).

## Running

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
./run_ebeamwriter.sh                       # unit tests + golden (~3 min)
./run_ebeamwriter.sh --mutations --legacy  # + deliberate-bug check + byte identity vs master
julia -t 8  --project=. run_plate.jl       # ~5 min
julia -t 5  --project=. run_physics.jl     # ~3 min
julia -t 10 --project=. run_pec.jl         # ~1 h (labels, training, comparison, MC check)
julia --project=. make_plots.jl
```

`results/{plate,physics,pec,plots}` hold the summaries, small TSVs and PNGs, and are tracked.
The per-frame maps `results/plate/frame_dT_K.tsv` and `throttle_factor_frames*.tsv` (4–14 MB) are gitignored too.  `results/large/` holds the blanking schedule CSV (2.0M frames x 2 passes), throttle schedules,
full dose maps and plate snapshots.  It is gitignored.

## Machine model

Columns sit on a hexagonal lattice of pitch P (row spacing P√3/2, odd rows offset by P/2).  Each
column owns the brick cell around its centre.  The brick cells tile the plane exactly once and have
the same lattice and area as the hexagonal Voronoi cells.  The plate moves under all columns at
once, so every column follows the same serpentine of stripes of height W (its beam field) inside
its cell.  P is the smallest pitch (on a 5 µm grid) at which no more than N cells intersect the
quality area.  A frame is a W x W tile and belongs to the column whose cell contains its centre.

The stage speed is the minimum of four limits:

- stage: `v_max`;
- current: `v_I = passes · I_col / (W · D_max)`, with `D_max = 1.6 × dose` (the PEC headroom);
- data: `v_D = R · px² / (W · bits)`;
- deflection (MAPPER): `px · f_deflect`.

The write time is the slowest column's sum of `passes × (stripe length + W run-in) / v + turnaround`.

| preset | keV | beams | spot | current | dose | pixel / bits / passes | data | stage | field |
|---|---|---|---|---|---|---|---|---|---|
| MBMW-50kV-262k (default) | 50 | 512² = 262,144, pitch 160 nm | 20 nm FWHM | 1 µA/column (3.8 nA/beam) | 100 µC/cm² | 10 nm / 4 bit / 2 | 120 Gb/s | 3.5 mm/s | 81.92 µm |
| MBMW-50kV-590k | 50 | 768² = 589,824 | 20 nm | 1 µA | 100 | 10 nm / 4 / 2 | 300 Gb/s | 3.5 mm/s | 122.88 µm |
| MAPPER-5kV-13k | 5 | 13,260 beams × 40 beamlets × 0.28 nA = 148 µA | 25 nm | 148 µA | 30 | 3.5 nm / 1 / 1 | 13,260 × 3.5 Gb/s | ≤ 30 mm/s, 2 µm deflection at 6 MHz | 26.5 mm |
| MAPPER-5kV-65k | 5 | 65,000 × 8 × 0.28 nA = 146 µA | 25 nm | 146 µA | 30 | 3.5 / 1 / 1 | 65,000 × 3.5 Gb/s | ≤ 30 mm/s | 130 mm |

Plate: 152.4 × 152.4 × 6.35 mm, quality area 132 × 104 mm, 4x.  At 4x the die is 10.00 × 10.01 mm,
so 12 × 10 = 120 dies fit with 0.32 mm scribes.  MBMW runs with 16 columns (pitch 37.72 mm); MAPPER
with one column, like the real tool.

### Assumed numbers (not from public specifications)

| quantity | value | where |
|---|---|---|
| column count, MBMW | 16 | `run_plate.jl --ncol` |
| passes MBMW / MAPPER | 2 / 1 | `machine.jl` |
| PEC headroom (gray range) | 1.6 × nominal, dmin 0.2 | `pec_headroom` |
| stripe turnaround | 0.5 s | `stage_turn_s` |
| stage / deflection placement noise per pass | 0.3 / 0.2 nm (MBMW), 0.5 / 0.5 nm (MAPPER), 1σ | `machine.jl` |
| beamlet current spread | 2 % 1σ raw, 0.5 % after calibration | `beamlet_nonuni`, `run_physics.jl` |
| column fog | η 0.03, σ 5 mm (50 keV); η 0.02, σ 0.5 mm (5 keV) | presets |
| resist (CAR, C8H8O, 1.18 g/cm³) | 100 nm (50 keV), 50 nm (5 keV), acid blur σ 15 / 10 nm, threshold 0.5 of a large pad | presets |
| EUV blank | CAR / TaBN 60 nm (13.0 g/cm³) / Ru 2.5 nm / 40 × (Si 4.1, Mo 2.8 nm) / LTEM (SiO₂ + 7.5 % Ti, 2.21 g/cm³) | `mc.jl` |
| Cr blank | CAR / Cr 70 nm / fused silica | `mc.jl` |
| LTEM thermal | k 1.31 W/mK, ρ 2210, c_p 767 J/kgK, CTE 0.03 ppm/K, ν 0.17, ε 0.9 | `thermal.jl` |
| fused silica thermal | k 1.38, ρ 2200, c_p 740, CTE 0.5 ppm/K | `thermal.jl` |
| resist heating sensitivity | 0.3 % dose per K | `run_plate.jl` (`s_T`) |
| dose latitude | 0.95 nm CD per % dose (PV band 4.5–4.9 nm per edge for ±5 %, run_pec) | `run_plate.jl` |
| heating correction efficiency | 80 % | `run_plate.jl` |
| CD / placement budgets | 0.5 nm CD from heating, 1 nm 3σ placement | verdict |
| VSB reference | 2 µm max shot, 50 ns settle, 800 A/cm², 100 µC/cm² | `vsb_time_s`, `run_plate.jl` |
| sensors | SE1 collection 0.3 (hypothetical per-beam array); BSE column detector collection 0.5; 25 % of the dose kept for the last pass | `run_physics.jl` |
| column current drift | random walk, 1 % / √h | `run_physics.jl` |
| run-length data coding | (gray bits + 14) per run | `run_plate.jl` |

## Results

### Data path (MBMW-50kV-262k, 16 columns)

- **Frames.** There are 1612 × 1270 = 2,047,240 frames of 81.92 µm, and every frame belongs to exactly one column (checked).  Each frame is 8192² = 6.7e7 pixels, which at 4 bit × 2 passes is 5.4e8 bit.  A frame takes 46.8 ms.
- **Data rates.** The raw rate is 11.5 Gb/s per column, so 120 Gb/s is not the limit: the stage at 3.5 mm/s is.  The current limit alone would allow 15.3 mm/s and the data limit 36.6 mm/s.  Run-length coding brings the mean down to 2.2e6 bit per frame (x246), and the peak rate is 0.09 Gb/s.
- **Volume and blanking.** The plate is 137 TB uncoded.  The blanking schedule (column, stripe, frame, pass, start time, density, bits) is in `results/large/blanking_schedule_mbmw.csv`.  The beam-on fraction is 0.30 mean and 0.42 max per frame.
- **Write time.** The plate takes **2.51 h** with 16 columns.  The charge-only bound is 0.07 h (4.1 mC of pattern charge at 1 µA per column), so the write is stage- and raster-bound and does not depend on the pattern.  The 590k variant takes 1.68 h.  MAPPER (1 column, 148 µA, 30 µC/cm²) is current-limited at 11.7 mm/s and takes 0.01 h.  It would need 25 Tb/s of blanker data, and its 25 nm spot, 5 keV energy and 30 µC/cm² dose are far from mask quality (see LER below).
- **Density.** The met1 density is 0.34 on average.  By averaging scale (max / p99 / std):

  | scale | max | p99 | std |
  |---|---|---|---|
  | 2.56 µm | 0.77 | 0.76 | 0.20 |
  | 20 µm | 0.49 | 0.45 | 0.06 |
  | 82 µm frame | 0.42 | 0.39 | 0.053 |
  | 1.3 mm | 0.36 | 0.36 | 0.06 |

  The outer frame ring of the die drops to about 0.10.  Column fog is 0.0089 of a large-pad exposure on average and varies by 0.0075 across the quality area.

**Raster multibeam vs VSB.** A VSB writer pays per shot.  A raster multibeam pays per area and per pass, whatever is drawn.

- **Measured shot counts.** The existing writer's rectangle fracture (`db_multibeam_writer fracture=circle`, report key `vsb_rect_shots`, on the same 10 nm bitmap) gives these counts per 81.92 µm frame:

  | frame | VSB shots | union slabs |
  |---|---|---|
  | dense | 691 | 657 |
  | sparse | 181 | 174 |
  | edge | 46 | 45 |
  | isolated | 6 | 6 |

  That is 1.03 shots per slab.
- **Whole plate.** With a 2 µm maximum shot, the long met1 rails need 3.4 shots per slab, which gives 3.0e9 VSB shots for the plate.  At 175 ns per shot that is 0.15 h per pass, or 0.3 h at 2 passes.  This counts shot time only; stage, subfield settling and calibration are excluded.
- **Verdict.** For a 130 nm-node Manhattan layer, **VSB is faster** than this multibeam (2.5 h).  The multibeam breaks even at 5.2e10 shots against the 16-column machine, and at 8.3e11 shots per column.  That is the regime of advanced-node OPC/ILT and curvilinear masks, where VSB shot counts reach 1e11 and more.  The multibeam frame time (47 ms) does not depend on the pattern; a VSB frame here takes 0.1 ms dense and 1 µs isolated.

### Physics (`results/physics/summary.txt`)

PSF fits use 1e5 electrons (5e4 at 5 keV).  η is the backscatter/forward energy ratio in the resist; z90 is the depth holding 90 % of the deposited energy.

| blank | keV | η_BSE | η_E | σ_s (nm) | η_s | σ_l (µm) | η_l | z90 |
|---|---|---|---|---|---|---|---|---|
| EUV | 50 | 0.174 | 0.124 | 574 | 0.111 | 6.9 | 0.377 | 14 µm |
| EUV | 5 | 0.529 | 0.368 | 50 | 1.55 | – | 0.000 | 89 nm |
| Cr/quartz | 50 | 0.128 | 0.076 | 367 | 0.010 | 7.4 | 0.413 | 16 µm |
| Cr/quartz | 5 | 0.283 | 0.170 | 64 | 1.03 | – | 0.000 | 126 nm |

At 5 keV the electrons stop within about 0.1 µm (KO range 0.49 µm).  The long-range term vanishes, and in the EUV blank it is replaced by a strong 50 nm short-range term from the TaBN/Mo stack.  The 50 keV forward term is sub-nm (no secondaries), so the resist blur comes from the 20 nm spot plus 15 nm acid diffusion (σ 17.2 nm).

**GEANT4 11.2.2 (option4 and Livermore, 200k electrons; built on spark in 20 s per case).**

- **Backscatter at 50 keV.** η_BSE is 0.168 / 0.180 against 0.174 here, and η_E is 0.114 / 0.123 against 0.124.  The long-range share of the resist energy (beyond / within 1 µm) is 0.369 / 0.404 in GEANT4 and 0.381 here.  The Julia MC therefore sits inside the spread between the two GEANT4 physics lists, so no correction factor was applied.
- **Resist energy at 50 keV.** The Julia MC puts 3–4 % more energy inside 100 nm and 10 % less into the resist overall (0.094 vs 0.104 keV/e).  The core within 10 nm is 0.67 vs 0.52, because the Julia MC has no delta rays.  The 15 nm acid blur hides most of this.
- **5 keV.** η_BSE is overestimated (0.53 vs 0.36 on the EUV blank, 0.28 vs 0.24 on Cr).  That is the known weakness of screened Rutherford on high-Z films at low energy (no Mott correction).  The resist energy distribution still agrees within 2 % at 100 nm.

**Noise** (line/space grating of 560 / 640 nm, PEC-corrected, 24 realisations; LER and CD are 3σ):

| machine | case | LER 3σ | CD 3σ |
|---|---|---|---|
| MBMW, 624 e per 10 nm pixel | shot noise | 0.51 nm (analytic 0.51) | 0.73 nm |
| MBMW | + raw 2 % beamlet spread | 1.05 nm | 1.5 nm |
| MBMW | 0.5 % calibrated beamlets + placement | 0.56 nm | 0.80 nm |
| MAPPER 5 keV, 30 µC/cm² (187 e/pixel) | shot noise | 0.99 nm | |
| MAPPER | + 2 % beamlets, one pass | 1.8 nm | 3.5 nm |

Shot-noise LER scales as dose^-1/2: 0.94 / 0.73 / 0.51 / 0.36 nm at 30 / 50 / 100 / 200 µC/cm².  The static beamlet spread, not shot noise, sets the LER until the beamlets are calibrated to about 0.5 %.

### Thermal verdict (`results/plate/summary.txt`)

- **Field heating.** At 100 % density the absorbed power is P = V·I·(1−η_E) = 6.3 mW at 143 nA delivered; the stage limit, not the 1 µA column limit, sets the delivered current.  The field is quasi-steady: the Péclet number is about 0.4, and the diffusion length is 270 µm over a frame dwell against an 82 µm field.  The surface temperature under the field rises by 26.5 K at the peak and 21.8 K on average.  On the densest frame (0.42) the field-mean rise is 9.2 K; across all frames it is 7.3 K mean and 8.9 K max.
- **Resist (CD).** The uniform part of the heating is absorbed by the dose-to-size calibration.  The variation about the median patterned frame (7.6 K) gives, at 0.29 nm/K, a CD error of 0.23 nm rms and 1.2 nm p99 without correction.  The coldest patterned frames (die-edge ring) reach −1.9 nm and the hottest +0.36 nm.  A predictive per-frame dose correction, computed from the same density map and assumed 80 % effective, leaves at most 0.38 nm, which is inside the 0.5 nm budget.
- **Placement.** Within the field, the thermal distortion over 100 % density is 0.04 nm on LTEM and 0.68 nm on fused silica (u* = (1+ν)αP/2πk).  At plate scale, a 16-column 2.5 h transient with radiative cooling (input 181 J, of which 162 J is radiated) heats the plate by 0.11 K at the writing point.  The placement error at write time is:

  | substrate | raw 3σ | 3σ after removing translation, rotation and magnification |
  |---|---|---|
  | LTEM | 0.17 nm | 0.05 nm |
  | fused silica | 3.0 nm | 0.83 nm |

  The other 15 columns add 0.075 K at a column, but this is global plate heating: the direct field of a neighbour one pitch away is 0.006 K.
- **Answer.** Disabling or throttling a column for heat is **not needed on the EUV/LTEM blank**, and it would not help:
  1. The CD effect is dominated by frames that are too *cold* (sparse frames), and throttling can only cool.
  2. The predictable part is removed by dose, and what remains (0.38 nm max) is inside the budget.
  3. LTEM placement is 0.05 nm 3σ against a 1 nm budget.
  4. On fused silica the plate-scale placement (0.83 nm 3σ residual) is the problem, not local heat.  Disabling one column does not change the total energy; the remedies are a predictive placement correction or a lower plate-average power.
- **Where it would become needed.** With the 80 % correction, the residual reaches the budget when a frame runs 8.8 K hotter than the reference.  On this pattern that means a frame density above 0.75 at the nominal current, or a delivered column current above 1.0 µA per 100 % density, i.e. a stage above 24.5 mm/s (x7).  On fused silica, the in-field distortion alone reaches 1 nm at 211 nA.
- **Precomputed schedule.** If the stage ran at the current limit (x4.36 power), the residual after correction would reach 1.6 nm.  The band-limited throttle schedule (per frame, from the density map; `results/large/throttle_schedule_mbmw_band.csv`, `plots/throttle_schedule.png`) throttles 1.75M of 1.84M patterned frames (the cold die-edge ring sets the reference, so everything else must be slowed toward it) and adds 61 % to the write time with a shared stage, or 140 % if hot columns are disabled and revisited.  Removing the cold-frame error by *adding* dose at the edge ring (already part of the 80 % correction) is far cheaper than throttling, which is why the nominal answer is no throttle.  (Slowing a shared stage slows all 16 columns; disable-and-revisit costs more because the revisits are serial.)

### Sensors (`results/physics/summary.txt`)

- **Signal per pixel.** At 50 keV and 312 primaries per pixel per pass:
  - A hypothetical per-beam SE1 detector array gives g = 0.022 detected per primary (Lin-Joy SE1 0.075, collection 0.3), i.e. 7 quanta per pixel.
  - The column BSE detector gives g = 0.087, i.e. 27 quanta per pixel.
- **Bandwidth and latency.** Each beam runs at 1.1e4 pixels/s (91 µs dwell), so a per-beam detector needs about 22 kHz.  The two passes of a stripe are 10.8 s apart, which is the latency budget for feed-forward.
- **Fundamental limit.** From a measured pass, at most g/(1+g) of the shot-noise variance can be removed, and the last pass (25 % of the dose) cannot be corrected at all.  The LER ratio is therefore √(trim + (1−trim)/(1+g)), and the simulation follows it within statistics:

  | g | 0.022 | 0.1 | 0.3 | 1 | 3 | 10 |
  |---|---|---|---|---|---|---|
  | LER / LER without sensor | 0.987 | 0.96 | 0.91 | 0.79 | 0.67 | 0.57 |

  **With a realistic SE1 gain the benefit is about 1 % LER**, and that requires a per-beam detector array that does not exist.
- **BSE cannot help with shot noise.** The BSE exit radius at 50 keV is 7.3 µm rms against a 17 nm resist blur, so the attributable share is 4e-7 and the LER is 0.504 vs 0.506 nm.
- **Charging.** A 5 % unknown sensor gain error per pass (at g = 1) shifts CD by −0.09 nm.
- **What a sensor is good for.** The BSE column current (1.6e11 detected/s, 8e-5 relative in 1 ms) tracks column current drift precisely.  Under a 1 %/√h random walk, feeding it forward to pass 2 halves the drift CD error from 0.074 to 0.037 nm; the effect is small because the drift itself is small.
- **Beamlet calibration.** Mapping beamlet currents by lock-in on the column detector would take about 20 h for 0.5 % per beam, so beamlets are calibrated offline (Faraday array).

### PEC comparison (`results/pec/summary.txt`)

Same exposure model for all three (EUV blank, 50 keV, 1e5-electron PSF; short kernel at 10 nm,
long kernel at 320 nm, 17.2 nm resist blur).  Four 10.24 µm windows cut from the real plate
(dense, sparse, die edge, isolated lines), edges more than 1.92 µm from the window border.
EPE in nm (> 0 printed larger), PV band for ±5 % dose, runtime per window on the Mac.

| method | EPE rms | EPE max | CD rms | PVB | runtime (4 windows) |
|---|---|---|---|---|---|
| none (constant dose) | 4.67 | 10.7 | 13.0 | 3.62 | – |
| (a) rules (A(w,s) + mid/long density + corner factors) | 0.40 | 4.3 | 0.85 | 2.82 | 2.3 s |
| (b) iterative MC-table forward imaging | **0.037** | 0.87 | 0.05 | 2.79 | 35.8 s |
| (c) U-Net surrogate (Flux, 437k parameters) | 0.35 | 4.0 | 0.73 | 2.79 | 7.1 s |

Per frame (EPE rms none / rules / iterative / U-Net): dense 1.05 / 0.29 / 0.043 / 0.28, sparse
2.02 / 0.44 / 0.037 / 0.34, edge 9.07 / 0.52 / 0.018 / 0.45, isolated 9.13 / 0.54 / 0.019 / 0.48.
The die-edge and isolated windows behave alike because both sit in the low-density outer ring.
Without PEC the long-range backscatter (η_l 0.38 at σ_l 7 µm) shrinks sparse lines by 9 nm.
The worst EPE of every method is at corners and line ends (the column `corner` in the summary).

**Surrogate.** 30 training windows of 7.68 µm, split **by window** 20 / 5 / 5 (320 / 80 / 80 tiles
of 128 px); labels from (b) in 170 s, training 40 epochs in 1235 s.  It predicts the log-ratio
of the iterative dose to the rule dose.  Held-out test windows: weighted log-dose rms 0.058 vs
0.060 for rules alone; EPE rms 0.60 nm vs 0.68 (rules) and 0.025 (iterative).  **The U-Net only
modestly improves on the rules** and is 10x less accurate than the iterative correction it
learned from; it is 5x faster than (b).  More data and a larger receptive field (the model sees
1.28 µm tiles, the short-range backscatter σ is 0.56 µm) are the obvious next steps.  Since
(b) costs 3–14 s per 10 µm window on 10 threads, it is the method to use here.

**Independent MC check.** The corrected dose maps of the dense and sparse windows were
re-imaged by direct-transport MC (2 electrons per pixel, 2 seeds for the noise floor).  The
MC-vs-model EPE difference is −0.25 nm mean (dense) and +0.56 nm (sparse), the same for all
methods, with 2.4–2.6 nm rms excess over the 2.5 nm seed noise floor.  At this electron count
the check confirms the mean behaviour to about 0.5 nm but cannot rank the methods: the 0.04 vs
0.35 nm differences are far below its noise.  A converged MC check needs about 100x more
electrons (about 3 h per window on the Mac), which was not run.

## Tests

- `test_ebeamwriter.jl` (11 test sets, about 40k checks, 45 s):
  - the PSF integrates to 1+η (and +η_fog), and kernel tabulation conserves energy exactly;
  - MC backscatter: η(Si) and η(Au) in their experimental bands, energy conservation, a 5 keV range bound, and seed determinism across thread counts;
  - Poisson mean and variance, and latent-image variance against realisations;
  - moving source: the transient Green's function matches Rosenthal (rtol 1e-3), v → 0 gives P/2πkR, and the plate transient conserves energy;
  - hex brick cells tile the plane exactly once (20k random points), and every frame has exactly one column for N = 1, 7, 16, 37;
  - data-rate and write-time arithmetic, including the MAPPER limits;
  - a straight step edge prints at the drawn edge (L_edge = 0.5 of the pad), iterative PEC to th = 0.4 converges to dose 0.8 at the edge, and the rule engine is within 1 nm;
  - exact coverage and exact union (raster cross-check, gluing across strip cuts);
  - throttle schedule arithmetic, and exact removal of a similarity placement field;
  - sensor limit g/(1+g), and the feed-forward variance ratio against theory;
  - sub-pixel edge position.
- `mutations.jl`: 28 deliberate bugs, one per physics or arithmetic rule, each applied to a copy of the sources; all 28 are killed.  The first run left three survivors (multi-stratum kernel quadrature, the overhanging-frame clamp, the rule engine ignoring backscatter density); a test was added for each.
- `regress_ebeamwriter.jl`: 44 pinned metrics (rtol 1e-6) on a 12 × 12 µm clip of the real met1 (`fixtures/rubik_met1_clip.rects`, 219 rectangles).  The metrics cover MC, PSF, model, PEC (none/rules/iterative EPE, PVB and LER), machine, thermal, throttle and sensor.  Update the goldens with `--update-golden`, and only on purpose.
- `legacy/check_legacy_tools.sh`: checks that `db_multibeam_writer`'s default mode (4 configurations on 2 inputs) and `ebeam_mc.jl --synthetic-sky130` (every output file) are byte-identical between master, built from `git archive`, and this branch.  Neither tool is modified; the VSB count only reads the writer's existing circle-mode report.

## Limitations and judgment calls

- **Input design.** The SKY130 design is NV_NVDLA_rubik (routed by OpenROAD, 2227 failed nets) rather than the mpw-007 slot, which is not on spark.  Only met1 geometry is used.
- **MC.** The MC is single scattering with continuous slowing down: no secondaries, Mott corrections or charging.  GEANT4 bounds the effect (see above).  The physics grid is 10 nm for MAPPER too (its data pixel is 3.5 nm).
- **Thermal model.** The field temperature is the steady moving-source solution on a semi-infinite substrate with the MC depth profile.  The films (TaBN, Cr) are not resolved thermally.  The plate is thickness-averaged with radiative loss only (no chuck conduction, which would only lower the rise).  Plane-stress displacement uses the free-space Green's function without edge corrections.  The MAPPER thermal and placement numbers come from a cruder 1-D penetration estimate.
- **Resist heating sensitivity and correction efficiency.** These are assumptions (0.3 %/K, 80 %).  The verdict is given as thresholds so other values can be read off.
- **VSB.** The VSB time counts shot time only.  The shot count uses the existing writer's rectangle fracture plus a 2 µm maximum shot.
- **Run locations.** GEANT4 runs were single-threaded, niced, about 1 min each on spark, outside the GPU lock because they are neither GPU nor heavy.  Everything else ran on the Mac; the KLayout extraction job queued on spark was cancelled in favour of gdstk.
