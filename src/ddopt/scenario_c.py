"""Scenario C: the data qubit D idling while a neighbouring ancilla A is measured mid-circuit.

Hardware-informed model built from Quantum Machines' 14 Dec 2026 measurement-induced-dephasing runs on two
fixed-frequency transmon pairs (hardware/data/QM_mid_report.pdf). Every device number comes from QM's Table 2 / Fig. 2;
the readout-shift coefficients g_s come from hardware/analysis/readout_phase_model.py (fitted on Ramsey only, validated
on held-out Echo/XY4/CPMG-8).

Physics (all rates in rad/s, times in s). D's frequency, in the frame calibrated with A in |0> and no tone, is
    delta_D(t) = zeta * 1[A in |1> at t] + c_{s(t)} a^2 |alpha(t)|^2 + delta_qs
* zeta: static ZZ.  A in |1> relaxes to |0> at t_j ~ Exp(T1_A).
* alpha: A's readout-resonator field, a linear resonator driven by a square tone on [0, tau]:
      d alpha/dt = -(kappa/2 + i Delta_{s(t)}) alpha - i 1[t < tau]
  Delta_s is the tone's detuning from the dressed resonance for A in s. After tau the resonator rings down freely
  (QM's t_dep window); the detuning switches when A relaxes.
* c_s = g_s |kappa/2 + i Delta_s|^2, so g_s is D's steady-state shift with A in s at a = a_cal.
* delta_qs ~ N(0, sigma^2): D's quasi-static noise, sigma = sqrt(2)/T2*_D.
D's toggled phase is phi = integral y(t) delta_D(t) dt with y = +-1 flipping at the pi-pulse centres (instantaneous-flip
approximation; finite-width pi pulses only enter at second order, checked against ddopt.simulator in run_scenario_c.py).

D's idle channel is phase covariant, so with T1_D (gamma = 1 - exp(-T/T1_D)), white dephasing (rate 1/T_phi), the
measurement-induced dephasing bound Gamma_m (during the tone) and an incoherent error r_p per pi pulse, the average gate
infidelity is exactly
    1 - F = 1 - (Tr R / 2 + 1)/3,   Tr R = 1 + 2 sqrt(1-gamma) c q^n + (1-gamma) q^n,   q = 1 - 2 r_p
    c = Re E[exp(i(phi - theta))] * exp(-T/T_phi) * exp(-Gamma_m tau)
where theta is the virtual-Z correction: a single calibrated angle (static VZ) or an angle chosen by A's reported outcome
(conditional VZ / feedforward), with A's outcome misassigned with probability 1 - F_assign.
T1 is treated as sequence independent (true to first order; the Scenario A/B simulator showed equal T1 floors).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

TWO_PI = 2 * math.pi
ROOT = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class ChipModel:
    name: str
    tau: float            # A's tone length (s)
    t_dep: float          # ring-down wait after the tone (s)
    kappa: float
    delta_g: float
    delta_e: float
    g0: float             # D's steady-state shift, A in |0>, a = a_cal (rad/s)
    g1: float
    zeta: float
    T1_A: float
    T1_D: float
    T2s_D: float
    T_phi: float          # white (echo-limited) pure dephasing of D
    gamma_m: float        # measurement-induced dephasing bound (1/s), applied during the tone
    width: float          # pi-pulse length (s)
    r_pulse: float        # incoherent error per pi pulse
    assign: float         # A's assignment fidelity
    amp: float = 1.0      # a / a_cal
    tone_offset: float = 0.0  # shift of the tone relative to D's schedule (s)
    dt: float = 4e-9
    guard: float = 4e-9
    p1: float = 0.5       # probability A is |1> at the start (0.5 = A in |+>)

    @property
    def T(self) -> float:
        return self.tau + self.t_dep


def load_chip(name: str, **over) -> ChipModel:
    cfg = json.loads((ROOT / "configs" / f"scenario_c_{name}.json").read_text())
    d = cfg["model"]
    m = ChipModel(name=name, **{k: v for k, v in d.items()})
    return replace(m, **over)


@dataclass
class Draws:
    """Per-trajectory deterministic+stochastic detuning on the midpoint grid, and A's reported outcome."""
    t_mid: np.ndarray
    delta: np.ndarray     # (n_traj, K)
    reported: np.ndarray  # (n_traj,) 0/1
    dt: float
    model: ChipModel
    s0: np.ndarray | None = None   # A's state at t = 0
    tj: np.ndarray | None = None   # A's relaxation time (-1 if A started in |0>)


def draw(m: ChipModel, n_traj: int, seed: int) -> Draws:
    rng = np.random.default_rng(seed)
    K = int(round(m.T / m.dt))
    dt = m.T / K
    t_edges = np.arange(K + 1) * dt
    t_mid = t_edges[:-1] + dt / 2
    s0 = (rng.random(n_traj) < m.p1).astype(int)
    tj = np.where(s0 == 1, rng.exponential(m.T1_A, n_traj), -1.0)   # decay time; -1 = was |0>
    # A in |1> at step k?
    excited = (s0[:, None] == 1) & (t_mid[None, :] < tj[:, None])
    # resonator field, exact exponential steps with piecewise-constant detuning
    lam_e = m.kappa / 2 + 1j * m.delta_e
    lam_g = m.kappa / 2 + 1j * m.delta_g
    t_on, t_off = m.tone_offset, m.tone_offset + m.tau
    alpha = np.zeros(n_traj, complex)
    n_ph = np.empty((n_traj, K))
    for k in range(K):
        lam = np.where(excited[:, k], lam_e, lam_g)
        drive = 1.0 if (t_on <= t_mid[k] < t_off) else 0.0
        e = np.exp(-lam * dt)
        a_new = alpha * e + (-1j * drive) * (1 - e) / lam
        n_ph[:, k] = 0.5 * (np.abs(alpha) ** 2 + np.abs(a_new) ** 2)
        alpha = a_new
    c0 = m.g0 * abs(lam_g) ** 2
    c1 = m.g1 * abs(lam_e) ** 2
    stark = np.where(excited, c1, c0) * m.amp ** 2 * n_ph
    sigma = math.sqrt(2) / m.T2s_D
    delta = (m.zeta * excited + stark + sigma * rng.standard_normal(n_traj)[:, None]).astype(np.float32)
    del n_ph, stark
    # reported outcome: A's state at the end of the tone, misassigned with prob 1 - assign
    true_out = ((s0 == 1) & (tj > t_off)).astype(int)
    flip = rng.random(n_traj) > m.assign
    reported = np.where(flip, 1 - true_out, true_out)
    return Draws(t_mid=t_mid, delta=delta, reported=reported, dt=dt, model=m, s0=s0, tj=tj)


# ----------------------------------------------------------------------------------------------- schedules
def toggling(t_mid: np.ndarray, centers) -> np.ndarray:
    c = np.sort(np.asarray(centers, float))
    return np.where(np.searchsorted(c, t_mid) % 2 == 0, 1.0, -1.0)


def uniform_centers(n: int, T: float, t0: float = 0.0) -> np.ndarray:
    return t0 + T * (np.arange(1, n + 1) - 0.5) / n


def udd_centers(n: int, T: float) -> np.ndarray:
    k = np.arange(1, n + 1)
    return T * np.sin(np.pi * k / (2 * n + 2)) ** 2


def feasible(centers, m: ChipModel) -> bool:
    c = np.sort(np.asarray(centers))
    if len(c) == 0:
        return True
    half = m.width / 2
    if c[0] - half < m.guard - 1e-12 or c[-1] + half > m.T - m.guard + 1e-12:
        return False
    return bool(np.all(np.diff(c) >= m.width + m.guard - 1e-12))


def snap(centers, m: ChipModel, tick: float = 4e-9) -> np.ndarray:
    """Pulse starts on the 4 ns clock (QM's OPX)."""
    starts = np.round((np.asarray(centers) - m.width / 2) / tick) * tick
    return np.sort(starts + m.width / 2)


# ----------------------------------------------------------------------------------------------- figures of merit
def phases(d: Draws, centers) -> np.ndarray:
    return (d.delta @ toggling(d.t_mid, centers).astype(np.float32)).astype(float) * d.dt


def vz_angles(phi: np.ndarray, reported: np.ndarray, conditional: bool):
    if not conditional:
        return float(np.angle(np.mean(np.exp(1j * phi))))
    return {k: float(np.angle(np.mean(np.exp(1j * phi[reported == k])))) if np.any(reported == k) else 0.0
            for k in (0, 1)}


def coherence(phi, reported, theta) -> float:
    if isinstance(theta, dict):
        th = np.where(reported == 1, theta[1], theta[0])
    else:
        th = theta
    return float(np.mean(np.cos(phi - th)))


def infidelity_from(c_dephase: float, n: int, m: ChipModel) -> float:
    gamma = 1 - math.exp(-m.T / m.T1_D)
    q = (1 - 2 * m.r_pulse) ** n
    c = c_dephase * math.exp(-m.T / m.T_phi) * math.exp(-m.gamma_m * m.tau)
    trR = 1 + 2 * math.sqrt(1 - gamma) * c * q + (1 - gamma) * q
    return 1 - (trR / 2 + 1) / 3


def evaluate(centers, d_cal: Draws, d_eval: Draws, conditional: bool) -> float:
    """Calibrate the VZ on d_cal (an independent calibration run) and score on d_eval."""
    th = vz_angles(phases(d_cal, centers), d_cal.reported, conditional)
    c = coherence(phases(d_eval, centers), d_eval.reported, th)
    return infidelity_from(c, len(centers), d_eval.model)


def floor(m: ChipModel, n: int = 0) -> float:
    """Nothing removable left: T1_D, white dephasing, Gamma_m bound and n pulse errors."""
    return infidelity_from(1.0, n, m)
