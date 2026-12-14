Measurement-induced dephasing of a data qubit D during the readout of a neighbouring ancilla A, with and without
dynamical decoupling, on two fixed-frequency transmon chips (chip 1, chip 2). 2026-12-14.

mid_report.pdf      results, methods, device parameters, caveats
figures/            the report's figures (PDF and PNG)
chipN/data/<set>_fit.csv   one row per (amp_frac, tau_ns, arm, A_prep): C_raw, C_corr (in-situ readout-corrected),
                    C_corr_state (corrected with the calibrated confusion matrix), theta_corr, C_rel = C(a)/C(0),
                    dtheta = theta(a) - theta(0), P_A1 (fraction of shots where A reads 1), shots
chipN/data/<set>_fit.nc    the same, plus the averaged fringes p0(phase), the confusion matrices M00/M10 and the
                    post-selected (on A's outcome a_out) quantities
chipN/data/<set>_raw.nc    per-shot data: D's state and A's I/Q per (phase, position); 'position' maps to
                    (amp, tau, arm, prep) through its coordinates
  sets: minimal, grid (full amplitude x tau grid), detuned (tone detuned from A's resonator), plus (A in |+>),
        self_nbar (chip 1: Ramsey on A under its own tone). chip2/data/self_dephasing_of_A.csv: the same for chip 2.
  arms R / E / XY4 / CPMG8 are the DD arms; cal0 / cal1 are D's readout-calibration arms (D in |0> / X180).
code/               the QUA node (06w_measurement_induced_dephasing.py), its utilities (sequence building,
                    analysis) and combine_runs.py (merges jobs and runs the analysis). The node runs inside our
                    calibration framework (Qualibrate / QuAM); the analysis functions are self-contained.
