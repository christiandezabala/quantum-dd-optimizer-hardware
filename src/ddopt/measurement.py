"""Measurement-window noise on a data qubit while a neighbouring ancilla is read out.

Scenario (agreed with the Quantum Machines mentor, Dec 2026; see
``docs/WILLOW_MEASUREMENT_WINDOW.md``)::

    t < 0    : data qubit D and ancilla A reset to |0>.
               A is prepared in |0>, |1> or |+> (X180 or Y90 on A just before t = 0).
               D is prepared in the state under test (the channel metric averages over all of
               them; the |+x> fidelity is reported separately because it is the
               dephasing-sensitive state).
    t = 0    : the readout pulse on A's resonator starts. The whole DD window [0, T] on D
               runs *during* the measurement (no idle before/after the readout).
    t = T    : end of window; infidelity of D's idle channel is scored.

All of this enters the existing single-qubit simulator as an extra **classical detuning
trajectory** ``delta_meas(t)`` (rad/s) that is *added* to the stationary 1/f samples. The
simulator, optimiser and evaluation code are unchanged; they receive the summed trajectories
through their ``delta_traj`` / frozen-draw interfaces.

Model of ``delta_meas(t)`` (hbar = 1; all rates in 1/s, all frequencies in rad/s)
---------------------------------------------------------------------------------

1. **Residual ZZ through the coupler.** ``delta H = xi |1_D 1_A><1_D 1_A|`` (convention of
   tunable-coupler papers), so D's frequency is shifted by ``xi * n_A(t)``, ``n_A in {0, 1}``.
2. **Ancilla dynamics during readout.** ``n_A(0)``: 0 for |0>, 1 for |1>, and for |+> a fair
   coin per shot (the measurement projects A at t ~ 0; treating the projection as instantaneous
   is an approximation, the true collapse takes ~ 1/(measurement rate)). Afterwards ``n_A``
   is a two-state Markov chain with decay rate ``1/T1_anc + gamma_mit_down`` (1 -> 0) and
   excitation rate ``gamma_mit_up`` (0 -> 1); ``gamma_mit_*`` model measurement-induced state
   transitions. A jump makes the ZZ shift time dependent, which DD can only partly echo.
3. **Readout-crosstalk photons in D's resonator** (photon shot noise + ac-Stark shift).
   Steady-state mean photon number ``nbar`` is set from the target steady-state
   measurement-induced dephasing rate ``gamma_m = 8 chi^2 nbar / kappa`` (dispersive,
   ``chi << kappa`` limit; Gambetta et al. PRA 74, 042318 (2006)); ``chi`` is D's dispersive
   shift to that resonator (frequency shift of D per photon is ``2 chi``) and ``kappa`` the
   resonator linewidth. The resonator rings up from t = 0 as a coherent state:
   ``nbar(t) = nbar_s (1 - exp(-kappa t / 2))^2``, with ``nbar_s = nbar`` (A in |0>) or
   ``nbar * nbar_ratio_e`` (A in |1>), i.e. an optional state-dependent drive.

   * deterministic ac-Stark shift ``2 chi nbar(t)``;
   * photon shot noise: zero-mean Gaussian OU process with correlation time ``2/kappa`` and
     instantaneous standard deviation ``2 chi sqrt(nbar(t))`` (coherent-state number variance
     = nbar). Its motional-narrowing dephasing rate is ``(2 chi)^2 nbar (2/kappa) = gamma_m``.
     The non-stationary amplitude is implemented by scaling a unit stationary OU path by
     ``sqrt(nbar(t))`` (approximation for the ring-up transient).

   The Stark shift is **not** given to the controller as a known profile (no virtual-Z
   correction is applied for it); DD must echo it. Re-ringing of the resonator after an
   ancilla jump is ignored (``nbar_s`` follows the state at t = 0).

What is *not* modelled (out of scope by agreement): ancilla leakage, charge noise, Purcell decay
of D, thermal photons, more than one neighbour, correlated bursts, measurement back-action on
D beyond the classical frequency noise above, non-dispersive (high-power) readout effects.
ALL PARAMETER VALUES IN ``configs/willow_*.json`` ARE ASSUMPTIONS, NOT MEASUREMENTS.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass

import numpy as np

__all__ = [
    "MeasurementWindow",
    "ANCILLA_STATES",
    "ancilla_occupation",
    "photon_number",
    "measurement_detuning",
    "state_fidelity_plus",
]

ANCILLA_STATES = ("0", "1", "+")
TWO_PI = 2.0 * math.pi


@dataclass(frozen=True)
class MeasurementWindow:
    """Parameters of the extra detuning on D during A's readout (see module docstring).

    ``zz``: rad/s; ``T1_anc``: s (inf = none); ``gamma_mit_up/down``: 1/s; ``gamma_m``: 1/s
    (steady-state crosstalk dephasing rate of D); ``chi``, ``kappa``: rad/s;
    ``nbar_ratio_e``: photon number for A in |1> relative to A in |0>."""

    ancilla_state: str = "0"
    zz: float = 0.0
    T1_anc: float = math.inf
    gamma_mit_up: float = 0.0
    gamma_mit_down: float = 0.0
    gamma_m: float = 0.0
    chi: float = TWO_PI * 0.3e6
    kappa: float = TWO_PI * 5.0e6
    nbar_ratio_e: float = 1.0

    def validate(self) -> None:
        if self.ancilla_state not in ANCILLA_STATES:
            raise ValueError(f"ancilla_state must be one of {ANCILLA_STATES}")
        for k in ("gamma_mit_up", "gamma_mit_down", "gamma_m", "nbar_ratio_e"):
            if not getattr(self, k) >= 0:
                raise ValueError(f"{k} must be >= 0")
        if not (self.T1_anc > 0 and self.kappa > 0 and self.chi > 0):
            raise ValueError("T1_anc, kappa, chi must be > 0")

    @property
    def nbar(self) -> float:
        """Steady-state photon number giving ``gamma_m`` for A in |0>: ``gamma_m kappa / (8 chi^2)``."""
        return self.gamma_m * self.kappa / (8.0 * self.chi**2)

    @property
    def stark_shift(self) -> float:
        """Steady-state ac-Stark shift ``2 chi nbar`` (rad/s), A in |0>."""
        return 2.0 * self.chi * self.nbar

    @property
    def rate_down(self) -> float:
        return (0.0 if math.isinf(self.T1_anc) else 1.0 / self.T1_anc) + self.gamma_mit_down

    def to_dict(self) -> dict:
        d = asdict(self)
        d["T1_anc"] = "inf" if math.isinf(self.T1_anc) else self.T1_anc
        d["derived"] = {"nbar": self.nbar, "stark_shift_rad_s": self.stark_shift,
                        "rate_down_1_s": self.rate_down}
        return d


def ancilla_occupation(mw: MeasurementWindow, t: np.ndarray, n_traj: int,
                       rng: np.random.Generator) -> np.ndarray:
    """``n_A(t)`` in {0, 1}, shape ``(n_traj, len(t))``: initial state per ``ancilla_state``
    (|+> -> fair coin), then exact discrete-time sampling of the two-state Markov chain on the
    uniform grid ``t`` (transition matrix ``expm(Q dt)``)."""
    mw.validate()
    t = np.asarray(t, float)
    dt = float(t[1] - t[0])
    if mw.ancilla_state == "0":
        s0 = np.zeros(n_traj, dtype=np.int8)
    elif mw.ancilla_state == "1":
        s0 = np.ones(n_traj, dtype=np.int8)
    else:
        s0 = (rng.random(n_traj) < 0.5).astype(np.int8)
    up, down = mw.gamma_mit_up, mw.rate_down
    tot = up + down
    if tot == 0.0:
        return np.repeat(s0[:, None].astype(float), t.size, axis=1)
    e = math.exp(-tot * dt)
    p01 = up / tot * (1.0 - e)    # 0 -> 1 within dt
    p10 = down / tot * (1.0 - e)  # 1 -> 0 within dt
    u = rng.random((n_traj, t.size - 1))
    out = np.empty((n_traj, t.size), dtype=np.int8)
    out[:, 0] = s0
    for k in range(1, t.size):
        prev = out[:, k - 1]
        flip = np.where(prev == 1, u[:, k - 1] < p10, u[:, k - 1] < p01)
        out[:, k] = np.where(flip, 1 - prev, prev)
    return out.astype(float)


def photon_number(mw: MeasurementWindow, t: np.ndarray, nA0: np.ndarray) -> np.ndarray:
    """Mean photon number ``nbar(t)`` per trajectory (ring-up from t = 0), shape ``(n_traj, len(t))``."""
    ring = (1.0 - np.exp(-0.5 * mw.kappa * np.asarray(t, float))) ** 2
    ns = mw.nbar * np.where(np.asarray(nA0) > 0.5, mw.nbar_ratio_e, 1.0)
    return ns[:, None] * ring[None, :]


def measurement_detuning(mw: MeasurementWindow, t: np.ndarray, n_traj: int,
                         rng: np.random.Generator, *, return_parts: bool = False):
    """``delta_meas(t)`` (rad/s), shape ``(n_traj, len(t))`` = ZZ + ac-Stark + photon shot noise.

    Draw order from ``rng`` (fixed for reproducibility): ancilla initial coin (|+> only),
    ancilla jump uniforms, OU normals."""
    mw.validate()
    t = np.asarray(t, float)
    dt = float(t[1] - t[0])
    nA = ancilla_occupation(mw, t, n_traj, rng)
    zz = mw.zz * nA
    nb = photon_number(mw, t, nA[:, 0])
    stark = 2.0 * mw.chi * nb
    tau_c = 2.0 / mw.kappa
    a = math.exp(-dt / tau_c)
    g = rng.standard_normal((n_traj, t.size))
    ou = np.empty_like(g)
    ou[:, 0] = g[:, 0]
    s = math.sqrt(1.0 - a * a)
    for k in range(1, t.size):
        ou[:, k] = a * ou[:, k - 1] + s * g[:, k]
    shot = 2.0 * mw.chi * np.sqrt(nb) * ou
    total = zz + stark + shot
    if return_parts:
        return total, {"n_A": nA, "zz": zz, "stark": stark, "shot": shot, "nbar": nb}
    return total


def state_fidelity_plus(channel_ptm, target_unitary: np.ndarray) -> float:
    """Fidelity of the |+x> input state after the noisy channel vs the ideal target:
    ``F = (1 + [R_t^T R]_{xx} + [R_t^T R]_{x0}) / 2`` with PTMs in the (I, X, Y, Z) basis."""
    from ddopt.simulator import _unitary_ptm  # internal helper; same PTM convention

    R = np.asarray(channel_ptm, float)
    Rt = _unitary_ptm(np.asarray(target_unitary, complex))
    E = Rt.T @ R
    return float(0.5 * (1.0 + E[1, 1] + E[1, 0]))
