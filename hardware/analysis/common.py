"""Shared loaders and device constants for the QM hardware data (14 Dec 2026, two fixed-frequency chips).

Every device number below is copied from QM's report (hardware/data/QM_mid_report.pdf, Table 2 and Fig. 2).
Nothing here is fitted except where a function says so.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)

ARMS = ("R", "E", "XY4", "CPMG8")
N_PULSES = {"R": 0, "E": 1, "XY4": 4, "CPMG8": 8}
AXES = {"R": [], "E": ["Y"], "XY4": ["X", "Y", "X", "Y"], "CPMG8": ["Y"] * 8}

# QM report Table 2 and Fig. 2 (A's resonator: kappa and drive detunings from the dressed |g>, |e> resonances).
DEVICES = {
    "chip1": dict(
        kappa_A=2 * np.pi * 2.5e6, delta_g=2 * np.pi * 1.20e6, delta_e=2 * np.pi * -3.10e6,
        t_dep=400e-9, t_pi=40e-9,
        T1_A=71e-6, T1_D=122e-6, T2s_D=17e-6, T2e_D=130e-6,
        zz=2 * np.pi * 175e3,          # magnitude only (sign not reported)
        rb_D=0.9996, assign_A=(0.96, 0.98),
        n_cal=9.0, tau_ro=1.0e-6,      # A's standard readout: square, 1 us
    ),
    "chip2": dict(
        kappa_A=2 * np.pi * 0.16e6, delta_g=2 * np.pi * 0.00e6, delta_e=2 * np.pi * -1.34e6,
        t_dep=5600e-9, t_pi=32e-9,
        T1_A=30e-6, T1_D=55e-6, T2s_D=(71e-6, 90e-6), T2e_D=83e-6,
        zz=2 * np.pi * -210.7e3,
        rb_D=0.9977, assign_A=(0.85, 0.93),   # 86% in QM's Sec. 6 caveats
        n_cal=None, tau_ro=4.4e-6,     # n_bar 4-70 (model dependent); A's standard readout: square, 4.4 us
    ),
}


def load_fit(name: str) -> list[dict]:
    rows = list(csv.DictReader(open(DATA / f"{name}_fit.csv")))
    for r in rows:
        r["amp"] = float(r.pop("amp_frac"))
        r["tau"] = int(r.pop("tau_ns")) * 1e-9
        r["prep"] = r.pop("A_prep")
        for k in ("C_raw", "C_corr", "C_corr_state", "theta_corr", "C_rel", "dtheta", "P_A1", "shots"):
            if k in r:
                r[k] = float(r[k])
    return rows


def series(rows, key: str, *, amp, arm, prep, unwrap=False):
    """(tau array, value array) for one (amp, arm, prep), sorted by tau."""
    pts = sorted((r["tau"], r[key]) for r in rows if r["amp"] == amp and r["arm"] == arm and r["prep"] == prep)
    t = np.array([p[0] for p in pts])
    y = np.array([p[1] for p in pts])
    if unwrap and len(y):
        y = np.unwrap(y)
    return t, y


def gamma_fit(t, crel):
    """Gamma_m from ln C_rel = -Gamma tau through the origin; returns (Gamma, stderr from residual scatter)."""
    y = np.log(crel)
    g = -np.sum(t * y) / np.sum(t * t)
    res = y + g * t
    se = np.sqrt(np.sum(res ** 2) / (len(t) - 1) / np.sum(t * t))
    return g, se
