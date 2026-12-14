"""Shot-level emulation of QM's node 06w (measurement-induced dephasing of D during A's readout).

The goal is a simulated experiment that is exactly in line with the protocol QM ran on 14 Dec 2026
(hardware/qm_code/06w_measurement_induced_dephasing.py), so that its output can be analysed by QM's own analysis code
and compared one-to-one with their data, and so that the proposed new arms are predicted under the same protocol.

What is reproduced from the node (same names, same structure):
  * settings (amp_fraction, tau_ns, arm, prep) with arms R / E / XY4 / CPMG8 plus cal0 / cal1 for every (a, tau, prep);
  * D: Y90 ending at t = 0, the arm's pi pulses (centres from QM's pi_centres / arm_window), wait t_dep, X90(phi) at
    num_phases phases, readout of D with an A-state-dependent confusion matrix; cal0 (D left in |0>), cal1 (x180,
    then wait), no final pulse;
  * A: prepared in |0>, |1> or |+>, square tone of amplitude a x a_cal and length tau, single-shot I quadrature saved;
  * output: an xarray Dataset with the node's layout, d (phase, position), d_shots / ia_shots (shot, phase, position)
    and position coordinates amp / tau / arm / prep, analysed by QM's analyse().
What is new (the improved protocol, a minimal change to the node): arms with suffix "w" whose pi pulses span the whole
window [0, tau + t_dep] (so D is not left unprotected during the ring-down), and explicit-centre arms (optimized
schedules) registered with register_arm().

Physics comes from ddopt.scenario_c (validated on QM's data). Added here, per shot:
  * D's Bloch vector: transverse length exp(-T/2T1_D) exp(-T/T_phi) q^n, angle from the toggling-frame phase; z relaxes
    towards |0> with T1_D between pulses and flips at each pi pulse (matters for cal1);
  * the final X90(phi): P0 = (1 + cos(phi) y - sin(phi) x)/2;
  * D's readout: P(read 0) = P0 M00(A) + (1 - P0) M10(A), with M from QM's Table 3 for A's state at D's readout;
  * A's single-shot I: the time-weighted mean of A's state during the tone times a separation S(tau), plus unit Gaussian
    noise. S(tau) = k * integral_0^tau |alpha_g - alpha_e| dt / sqrt(tau) with one constant k per chip fitted to the
    blob separations measured in QM's A-in-|+> runs.
Not modelled: Gamma_m (set by the caller, default 0), the 1.2 a_cal threshold loss, A leaving the qubit subspace,
leakage or heating, drift between jobs.
"""
from __future__ import annotations

import importlib.util
import math
import sys
import types
from dataclasses import replace
from pathlib import Path

import numpy as np

from ddopt.scenario_c import ChipModel, draw, load_chip, toggling

ROOT = Path(__file__).resolve().parents[2]
QM_CODE = ROOT / "hardware" / "qm_code" / "measurement_induced_dephasing.py"

# QM report Table 3: D's readout, P(read 0 | D in |0>) and P(read 0 | D in |1>), for A in |0> / |1> (range midpoints).
CONFUSION = {
    "chip1": {0: (0.98, 0.05), 1: (0.98, 0.47)},
    "chip2": {0: (0.84, 0.275), 1: (0.575, 0.175)},
}
# Two-Gaussian separation of A's I quadrature measured in the A-in-|+> runs at a = a_cal (hardware/results/plus_postselect.json)
MEASURED_SEPARATION = {"chip1": {512: 3.4, 1024: 5.0}, "chip2": {2048: 1.6, 4416: 3.3}}


def load_qm_module():
    """Import QM's analysis/sequence module verbatim; its framework imports (qualibrate, quam) are stubbed because only
    the pure functions (pi_centres, arm_window, fringe_fit, analyse, ancilla_thresholds) are used."""
    if "qm_mid" in sys.modules:
        return sys.modules["qm_mid"]
    for name in ("qualibrate", "qualibrate.core", "qualibrate.core.parameters", "qualibration_libs",
                 "qualibration_libs.parameters"):
        if name not in sys.modules:
            sys.modules[name] = types.ModuleType(name)
    sys.modules["qualibrate"].NodeParameters = type("NodeParameters", (), {})
    sys.modules["qualibrate.core.parameters"].RunnableParameters = type("RunnableParameters", (), {})
    sys.modules["qualibration_libs.parameters"].CommonNodeParameters = type("CommonNodeParameters", (), {})
    sys.modules["qualibration_libs.parameters"].QubitsExperimentNodeParameters = type("QENP", (), {})
    spec = importlib.util.spec_from_file_location("qm_mid", QM_CODE)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["qm_mid"] = mod
    spec.loader.exec_module(mod)
    return mod


QM = None
EXTRA_ARMS: dict[str, dict] = {}   # name -> {"axes": [...], "centres_ns": fn(tau_ns, t_dep_ns) or None, "span": "tau"|"window"}
XY_AXES = {4: ["X", "Y", "X", "Y"], 8: ["X", "Y", "X", "Y", "Y", "X", "Y", "X"]}


def _qm():
    global QM
    if QM is None:
        QM = load_qm_module()
    return QM


def register_arm(name: str, axes: list[str], centres_ns=None, span: str = "window") -> None:
    """New arm for the improved protocol. span="window": pi centres T (k - 1/2)/n over T = tau + t_dep (or explicit
    centres_ns(tau, t_dep)); no separate t_dep wait. Axes follow QM's AXIS_ANGLE names."""
    EXTRA_ARMS[name] = {"axes": list(axes), "centres_ns": centres_ns, "span": span}


for _n, _ax in XY_AXES.items():
    register_arm(f"XY{_n}w", _ax)
register_arm("CPMG8w", ["Y"] * 8)


def arm_centres_ns(arm: str, tau_ns: int, t_dep_ns: int) -> list[float]:
    qm = _qm()
    if arm in EXTRA_ARMS:
        e = EXTRA_ARMS[arm]
        if e["centres_ns"] is not None:
            return list(e["centres_ns"](tau_ns, t_dep_ns))
        T = tau_ns + t_dep_ns if e["span"] == "window" else tau_ns
        n = len(e["axes"])
        return [T * (k - 0.5) / n for k in range(1, n + 1)]
    if arm in qm.CAL_ARMS:
        return []
    return qm.pi_centres(arm, tau_ns)


def feasible(arm: str, tau_ns: int, t_dep_ns: int, t_pi_ns: int) -> bool:
    """QM's arm_window rule: no overlap, inside the span, pulse starts on the 1 ns grid."""
    c = arm_centres_ns(arm, tau_ns, t_dep_ns)
    span = tau_ns + (t_dep_ns if arm in EXTRA_ARMS and EXTRA_ARMS[arm]["span"] == "window" else 0)
    prev = 0.0
    for x in c:
        s0 = x - t_pi_ns / 2
        if abs(s0 - round(s0)) > 1e-9 or s0 < prev - 1e-9 or s0 + t_pi_ns > span + 1e-9:
            return False
        prev = s0 + t_pi_ns
    return True


def _sep_shape(m: ChipModel, tau: float) -> float:
    lam_g = m.kappa / 2 + 1j * m.delta_g
    lam_e = m.kappa / 2 + 1j * m.delta_e
    t = np.linspace(0, tau, 400)
    ag = (1 - np.exp(-lam_g * t)) / lam_g
    ae = (1 - np.exp(-lam_e * t)) / lam_e
    return float(np.trapezoid(np.abs(ag - ae), t) / math.sqrt(tau))


def separation_constant(chip: str) -> float:
    m = load_chip(chip)
    pts = MEASURED_SEPARATION[chip]
    x = np.array([_sep_shape(m, t * 1e-9) for t in pts])
    y = np.array(list(pts.values()))
    return float(np.dot(x, y) / np.dot(x, x))


def simulate_setting(m: ChipModel, chip: str, amp: float, tau_ns: int, arm: str, prep: str, phases: np.ndarray,
                     shots: int, rng_seed: int, k_sep: float):
    """Returns d_shots (shots, phases) of D's 0/1 outcome (1 = read |1>) and ia_shots (shots, phases)."""
    qm = _qm()
    t_dep_ns = int(round(m.t_dep * 1e9))
    p1 = {"0": 0.0, "1": 1.0, "plus": 0.5}[prep]
    mm = replace(m, tau=tau_ns * 1e-9, amp=amp, p1=p1)
    n_traj = shots * len(phases)
    d = draw(mm, n_traj, rng_seed)
    rng = np.random.default_rng(rng_seed + 7)
    T = mm.T
    # A's state: during the tone (time-weighted for the I quadrature) and at D's readout (end of the window)
    tau = mm.tau
    excited_frac = np.where(d.s0 == 1, np.clip(np.where(d.tj < 0, 0, d.tj), 0, tau) / tau, 0.0)
    a_at_readout = ((d.s0 == 1) & (d.tj > T)).astype(int)
    S = k_sep * _sep_shape(mm, tau) if amp > 0 else 0.0
    ia = (excited_frac - 0.5) * S + rng.standard_normal(n_traj)
    # D
    if arm in qm.CAL_ARMS:
        z0 = 1.0 if arm == "cal0" else -1.0
        zf = 1 - (1 - z0) * math.exp(-T / m.T1_D)
        P0 = np.full(n_traj, (1 + zf) / 2)
    else:
        cen = np.array(arm_centres_ns(arm, tau_ns, t_dep_ns)) * 1e-9
        n = len(cen)
        phi = (d.delta @ toggling(d.t_mid, cen).astype(np.float32)).astype(float) * d.dt
        r = math.exp(-T / (2 * m.T1_D)) * math.exp(-T / m.T_phi) * math.exp(-m.gamma_m * tau) * (1 - 2 * m.r_pulse) ** n
        psi = (-1) ** n * phi            # fringe-phase convention fitted to QM's data (Sec. readout model)
        if n % 2 == 1:                   # an odd number of pi pulses mirrors D's transverse vector
            psi = psi + math.pi
        ph = np.tile(phases, shots)      # shot-major, phase-minor
        x, y = r * np.cos(psi), r * np.sin(psi)
        P0 = 0.5 * (1 + np.cos(ph) * y - np.sin(ph) * x)
    M00 = np.where(a_at_readout == 1, CONFUSION[chip][1][0], CONFUSION[chip][0][0])
    M10 = np.where(a_at_readout == 1, CONFUSION[chip][1][1], CONFUSION[chip][0][1])
    p_read0 = P0 * M00 + (1 - P0) * M10
    dsh = (rng.random(n_traj) > p_read0).astype(np.int64)  # 1 = D read as |1>
    return dsh.reshape(shots, len(phases)), ia.reshape(shots, len(phases))


def run_node(chip: str, amps, taus_ns, arms, preps, shots: int, num_phases: int = 8, seed: int = 0,
             model_over: dict | None = None):
    """Emulate one job of node 06w (with cal arms) and analyse it with QM's analyse(). Returns (raw ds, analysed ds)."""
    import xarray as xr
    qm = _qm()
    m = load_chip(chip, **(model_over or {}))
    t_pi = int(round(m.width * 1e9))
    t_dep_ns = int(round(m.t_dep * 1e9))
    phases = 2 * np.pi * np.arange(num_phases) / num_phases
    all_arms = list(arms) + ["cal0", "cal1"]
    settings = [(a, t, arm, pr) for a in amps for t in taus_ns for arm in all_arms for pr in preps
                if arm in qm.CAL_ARMS or arm == "R" or feasible(arm, t, t_dep_ns, t_pi)]
    k = separation_constant(chip)
    d_sh = np.zeros((shots, num_phases, len(settings)), np.int64)
    ia_sh = np.zeros((shots, num_phases, len(settings)))
    for pos, (a, t, arm, pr) in enumerate(settings):
        s = (seed * 1000003 + pos * 7919) % (2 ** 31)
        d_sh[:, :, pos], ia_sh[:, :, pos] = simulate_setting(m, chip, a, t, arm, pr, phases, shots, s, k)
    ds = xr.Dataset(
        {"d": (("phase", "position"), d_sh.mean(0)), "d_shots": (("shot", "phase", "position"), d_sh),
         "ia_shots": (("shot", "phase", "position"), ia_sh)},
        coords={"phase": phases, "position": np.arange(len(settings)),
                "amp": ("position", [s[0] for s in settings]), "tau": ("position", [s[1] for s in settings]),
                "arm": ("position", [s[2] for s in settings]), "prep": ("position", [s[3] for s in settings])})
    p = types.SimpleNamespace(amp_fractions=list(amps), taus_ns=list(taus_ns), arms=list(arms),
                              ancilla_preps=list(preps), readout_calibration_arms=True)
    # QM's analyse() indexes arms through all_arms(p); a stand-in confusion matrix is unused when cal arms exist
    out = qm.analyse(ds, p, [[0.98, 0.02], [0.05, 0.95]])
    return ds, out


def feedforward_contrast(out, amp, tau, arm, prep="plus"):
    """Contrast after a virtual Z conditioned on A's outcome: outcome-weighted mean of QM's post-selected C_cond."""
    sel = dict(amp=amp, tau=tau, arm=arm, prep=prep)
    c = out["C_cond"].sel(**sel).values
    w1 = float(out["P_A1"].sel(**sel).values)
    return float((1 - w1) * c[0] + w1 * c[1])
