# Hardware data (Quantum Machines, 14 Dec 2026) and our analysis

- `data/`: QM's fit tables (CSV) and report (`QM_mid_report.pdf`), copied verbatim from what Gilad Sivan shared.
- `raw/`: single-shot data for the A-in-|+> runs (`chip{1,2}_plus_raw.nc`). The full raw grids (e.g. `chip2_grid_raw.nc`, 76 MB) are not committed.
- `qm_code/`: QM's QUA node and analysis code, verbatim.
- `analysis/`: our scripts (run from this folder, `pip install xarray netCDF4 cma`):
  `readout_phase_model.py` -> `zz_relaxation_check.py` -> `plus_postselect.py` -> `validate_scenario_c.py` -> `make_figures.py`.
- `results/`: JSON outputs of those scripts.

These are QM's hardware runs. No optimized or whole-window DD schedule from this repo has run on hardware.
