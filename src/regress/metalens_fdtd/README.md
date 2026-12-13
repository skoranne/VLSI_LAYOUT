# Meta-lens / LiNbO3 nonlinear FDTD regression

Integrates MAGPARSER/KLayout layout export with a Julia LiNbO3 nonlinear FDTD solver.

- `export_boxes.py`: exports a selected OASIS/GDS layer as nm boxes via KLayout (`klayout -b -r ...`).
- `ln_fdtd_compact.jl`: 1D normalized-unit FDTD with 4th-order compact (Lele) spatial derivative used for nonlinear-gradient correction; LiNbO3 chi2/chi3 model; sponge boundaries; writes `report.txt` + `probe.tsv`.
- `run_metalens_magparser.sh`: end-to-end regression: export layer -> run FDTD -> self-check PASS.

GEANT4 comparison is recorded as photon-transport energy-sanity reference only (GEANT4 TSV bridge is particle transport, not optical FDTD); report marks `comparison_physically_equivalent=false`.

Run:
```bash
bash src/regress/metalens_fdtd/run_metalens_magparser.sh --design /scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/SMALL_SDT/SDT_16.oas --layer 66/20 --out /tmp/metalens_fdtd
```

Testcase download + simulation (real LiNbO3 metasurface data):
```bash
bash src/regress/metalens_fdtd/run_ln_testcases.sh
```
Downloads `Simulation_data.zip` / `Measurement_data.zip` from
`metaleixu/Data-for-Reversible-Thermal-Tuning-of-High-Q-Non-Local-Lithium-Niobate-Metasurfaces`,
extracts COMSOL-exported spectra/Q tables, then runs compact 4th-order
FDTD parameter sweeps (gap/xc) and writes a report/summary.
