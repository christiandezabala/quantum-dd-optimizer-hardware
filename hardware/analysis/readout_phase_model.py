"""Step 1a: a model of the frequency shift that A's readout tone imposes on D, fitted on the Ramsey arm only and
tested on the held-out DD arms (Echo, XY4, CPMG-8).

Model (linear readout resonator, QM report Fig. 2). With A in |s>, A's resonator field obeys
    d alpha/dt = -(kappa/2 + i Delta_s) alpha - i eps        during the tone [0, tau]
    d alpha/dt = -(kappa/2 + i Delta_s) alpha                during the ring-down [tau, tau + t_dep]
so n_s(t) = |alpha(t)|^2 rings up and down on the time scale 2/kappa. We take D's frequency shift proportional to
the photon number:  delta_s(t) = g_s (a/a_cal)^2 n_s(t) / n_s,ss,  where n_s,ss is the steady-state photon number.
g_s (rad/s, one number per chip and A state) is the only fitted parameter; kappa and Delta_s are QM's values.
(For chip 2, kappa is uncertain, 0.13-0.18 MHz, so we also refit with kappa free as a check.)

D's measured phase change relative to a = 0, for an arm with n pi pulses (toggling function y = +-1, centres at
tau (k - 1/2)/n, nothing during t_dep), is
    dtheta_arm = (-1)^n * integral_0^{tau + t_dep} y(t) delta_s(t) dt
(the (-1)^n: after an odd number of pi pulses the accumulated phase is read out mirrored).
"""
from __future__ import annotations

import json

import numpy as np
from scipy.optimize import least_squares

from common import ARMS, DEVICES, N_PULSES, OUT, load_fit, series

DT = 2e-9


def photon_profile(t, tau, kappa, delta):
    """n(t)/n_ss for a square tone on [0, tau] followed by free ring-down (linear resonator)."""
    lam = kappa / 2 + 1j * delta
    on = t <= tau
    a = np.where(on, 1 - np.exp(-lam * np.minimum(t, tau)), 0j)
    a_tau = 1 - np.exp(-lam * tau)
    a = np.where(on, a, a_tau * np.exp(-lam * (t - tau)))
    return np.abs(a) ** 2


def toggling(t, tau, n):
    """+-1 switching function for n pi pulses centred at tau (k - 1/2)/n; +1 after the window keeps the last sign."""
    y = np.ones_like(t)
    for k in range(1, n + 1):
        y = np.where(t >= tau * (k - 0.5) / n, -y if False else y, y)
    s = np.ones_like(t)
    for k in range(1, n + 1):
        s = s * np.where(t >= tau * (k - 0.5) / n, -1.0, 1.0)
    return s


def predicted_dtheta(arm, tau, amp, g, dev, kappa=None):
    kappa = dev["kappa_A"] if kappa is None else kappa
    T = tau + dev["t_dep"]
    t = np.arange(0, T + DT / 2, DT)
    out = {}
    for prep, delta in (("0", dev["delta_g"]), ("1", dev["delta_e"])):
        d = g[prep] * amp ** 2 * photon_profile(t, tau, kappa, delta)
        n = N_PULSES[arm]
        y = toggling(t, tau, n)
        out[prep] = (-1) ** n * np.trapezoid(y * d, t)
    return out


def collect(rows, chip, amps):
    data = []
    for amp in amps:
        for arm in ARMS:
            for prep in ("0", "1"):
                t, y = series(rows, "dtheta", amp=amp, arm=arm, prep=prep, unwrap=True)
                for ti, yi in zip(t, y):
                    data.append((amp, arm, prep, ti, yi))
    return data


def fit_chip(chip, amps, free_kappa=False):
    dev = DEVICES[chip]
    rows = load_fit(f"{chip}_grid")
    data = collect(rows, chip, amps)
    train = [d for d in data if d[1] == "R"]
    test = [d for d in data if d[1] != "R"]

    def model(p, pts):
        g = {"0": p[0], "1": p[1]}
        kappa = p[2] if free_kappa else None
        return np.array([predicted_dtheta(arm, tau, amp, g, dev, kappa)[prep] for amp, arm, prep, tau, _ in pts])

    y_tr = np.array([d[4] for d in train])
    p0 = [-2 * np.pi * 50e3, -2 * np.pi * 50e3] + ([dev["kappa_A"]] if free_kappa else [])
    bounds = ([-np.inf, -np.inf] + ([2 * np.pi * 0.05e6] if free_kappa else []),
              [np.inf, np.inf] + ([2 * np.pi * 10e6] if free_kappa else []))
    res = least_squares(lambda p: model(p, train) - y_tr, p0, bounds=bounds, x_scale="jac")
    J = res.jac
    s2 = np.sum(res.fun ** 2) / max(1, len(y_tr) - len(p0))
    cov = np.linalg.pinv(J.T @ J) * s2
    pred_te = model(res.x, test)
    y_te = np.array([d[4] for d in test])
    per_arm = {}
    for arm in ("E", "XY4", "CPMG8"):
        m = np.array([d[1] == arm for d in test])
        per_arm[arm] = dict(rmse_model=float(np.sqrt(np.mean((pred_te[m] - y_te[m]) ** 2))),
                            rmse_zero=float(np.sqrt(np.mean(y_te[m] ** 2))),
                            n=int(m.sum()))
    out = dict(
        chip=chip, amps=amps, free_kappa=free_kappa,
        g0_kHz=float(res.x[0] / 2 / np.pi / 1e3), g1_kHz=float(res.x[1] / 2 / np.pi / 1e3),
        g0_err_kHz=float(np.sqrt(cov[0, 0]) / 2 / np.pi / 1e3), g1_err_kHz=float(np.sqrt(cov[1, 1]) / 2 / np.pi / 1e3),
        kappa_MHz=float((res.x[2] if free_kappa else dev["kappa_A"]) / 2 / np.pi / 1e6),
        train_rmse=float(np.sqrt(np.mean(res.fun ** 2))), n_train=len(train),
        test=per_arm,
        test_points=[dict(amp=d[0], arm=d[1], prep=d[2], tau_ns=round(d[3] * 1e9), meas=float(d[4]),
                          pred=float(p)) for d, p in zip(test, pred_te)],
    )
    return out


if __name__ == "__main__":
    results = {}
    results["chip1"] = fit_chip("chip1", [0.25, 0.5, 0.75, 1.0, 1.2])
    results["chip2"] = fit_chip("chip2", [0.25, 0.5, 0.75, 1.0, 1.2])
    results["chip2_free_kappa"] = fit_chip("chip2", [0.25, 0.5, 0.75, 1.0, 1.2], free_kappa=True)
    for k, r in results.items():
        print(f"{k}: g|0> = {r['g0_kHz']:+.1f} +- {r['g0_err_kHz']:.1f} kHz, g|1> = {r['g1_kHz']:+.1f} +- "
              f"{r['g1_err_kHz']:.1f} kHz, kappa/2pi = {r['kappa_MHz']:.3f} MHz, train RMSE {r['train_rmse']:.3f} rad")
        for arm, v in r["test"].items():
            print(f"   held-out {arm:5s}: RMSE model {v['rmse_model']:.3f} rad vs 'no shift' {v['rmse_zero']:.3f} rad (n={v['n']})")
    (OUT / "readout_phase_model.json").write_text(json.dumps(results, indent=1))
