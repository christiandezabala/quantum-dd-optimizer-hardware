# Hardware data (Quantum Machines, 14 Dec 2026) and our analysis

These are **QM's** hardware runs (Gilad Sivan), shared with the team on 14 Dec 2026 and copied here verbatim
(file names cleaned of upload prefixes). No schedule from this repository has run on hardware.

| Path | Content |
|---|---|
| `data/QM_mid_report.pdf` | QM's report: methods, device table, results, caveats |
| `data/<chip>_<set>_fit.csv`, `.nc` | QM's fitted results per (amp, tau, arm, A prep); sets: minimal, grid, detuned, plus, self_nbar |
| `data/figures/` | QM's figures (PDF); the three used in the report are stored once, as `figures/qm_fig_{sequence,chip2_grid,readout_pulses}.pdf` |
| `raw/<chip>_plus_raw.nc` | Single shots (D's state, A's I/Q) of the A-in-\|+> runs, used by `analysis/plus_postselect.py`. The other raw files QM shared (grid, minimal, detuned, self_nbar; 4--76 MB each) are not committed because of size |
| `qm_code/` | QM's QUA node (`06w_measurement_induced_dephasing.py`), its utilities and analysis (`measurement_induced_dephasing.py`, imported by QM as `calibration_utils.measurement_induced_dephasing`), `combine_runs.py`, QM's README |
| `qm_code/proposed/` | **Proposed** minimal change for the next run: whole-window arms `XY4w`, `XY8w`, `CPMG8w` and explicit-centre `custom_arms`; every change is marked `PROPOSED`; `whole_window_arms.diff` is the patch. Tested offline only |
| `analysis/` | Our analysis (run from this folder; needs `xarray netCDF4 cma`) |
| `results/` | JSON outputs of `analysis/` |

Analysis order: `readout_phase_model.py` (Stark model fitted on Ramsey, tested on held-out arms) →
`zz_relaxation_check.py` → `plus_postselect.py` (feedforward from single shots) → `validate_scenario_c.py`.
Figures and tables for the report: `python scripts/make_final_artifacts.py` from the repository root.
