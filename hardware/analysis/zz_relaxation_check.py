"""Step 1b: zero-parameter check of the chip-2 'A in |1>' contrast deficit at a = 0 (QM report Sec. 6, 4th caveat).

Hypothesis (QM's): static ZZ acts together with A's relaxation. A starts in |1>, decays at a random time t_j ~ Exp(T1_A);
before t_j, D is shifted by zeta (frame calibrated with A in |0>). D's phase is phi = integral y(t) zeta 1[t < t_j] dt
with y the arm's toggling function over [0, tau] and +-1 held through the unechoed t_dep. The fringe fit absorbs the mean
phase, so the predicted contrast ratio is |E exp(i phi)|. Inputs (QM Table 2): zeta/2pi = -210.7 kHz, T1_A = 30 us,
t_dep = 5.6 us. No parameter is fitted. The measurement is C(a=0, A|1>) / C(a=0, A|0>) from chip2_grid_fit.csv.
"""
import json
import sys

import numpy as np

sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import ARMS, DEVICES, OUT, load_fit, series  # noqa: E402
from readout_phase_model import toggling  # noqa: E402

dev = DEVICES["chip2"]
zeta, T1A, tdep = dev["zz"], dev["T1_A"], dev["t_dep"]


def predicted_ratio(arm, tau, n_pulses, t_after=tdep):
    T = tau + t_after
    t = np.linspace(0, T, 4001)
    y = toggling(t, tau, n_pulses)
    cum = np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))])  # integral_0^t y
    tj = t  # decay at t_j: phi = zeta * cum(t_j); survive whole window with prob exp(-T/T1A)
    pdf = np.exp(-tj / T1A) / T1A
    E = np.trapezoid(pdf * np.exp(1j * zeta * cum), tj) + np.exp(-T / T1A) * np.exp(1j * zeta * cum[-1])
    return abs(E)


rows = load_fit("chip2_grid")
out = []
print("arm    tau(ns)  measured C(A1)/C(A0)   predicted")
for arm in ARMS:
    n = {"R": 0, "E": 1, "XY4": 4, "CPMG8": 8}[arm]
    t0, c0 = series(rows, "C_corr", amp=0.0, arm=arm, prep="0")
    t1, c1 = series(rows, "C_corr", amp=0.0, arm=arm, prep="1")
    for tau, a, b in zip(t0, c0, c1):
        p = predicted_ratio(arm, tau, n)
        out.append(dict(arm=arm, tau_ns=round(tau * 1e9), measured=b / a, predicted=p))
        print(f"{arm:6s} {tau*1e9:6.0f}   {b/a:8.3f}            {p:6.3f}")
m = np.array([o["measured"] for o in out]); p = np.array([o["predicted"] for o in out])
print(f"RMSE {np.sqrt(np.mean((m-p)**2)):.3f}; mean measured {m.mean():.3f}, mean predicted {p.mean():.3f}")
# what DD through t_dep would give at the standard 4.4 us readout (uniform CPMG-n over the whole 10 us window)
T = 4.4e-6 + tdep
for n in (0, 1, 4, 8, 16, 32):
    print(f"  CPMG-{n} spread over the full {T*1e6:.1f} us window: predicted ratio {predicted_ratio('x', T, n, 0.0):.3f}"
          if n else f"  no pulses, full window: {predicted_ratio('x', T, 0, 0.0):.3f}")
(OUT / "zz_relaxation_check.json").write_text(json.dumps(out, indent=1))
