"""Node 06w_measurement_induced_dephasing: dephasing of a data qubit D while a neighbour A is read out.

Protocol (Columbia MID proposal, Fig. W7): D in |+x> (Y90 ending at t = 0), A in |0>, |1> or |+>; at t = 0 a square
readout pulse of amplitude a and length tau on A's resonator (acquired, so A's outcome is kept); during [0, tau] one
DD arm on D (pi centres at tau (k - 1/2) / n); then t_dep for A's resonator to ring down, X90(phi) on D, readout of D.
"""

from dataclasses import fields
from typing import Dict, List, Literal, Optional, Tuple

import numpy as np
import xarray as xr
from qualibrate import NodeParameters
from qualibrate.core.parameters import RunnableParameters
from qualibration_libs.parameters import CommonNodeParameters, QubitsExperimentNodeParameters

# pi-pulse axes per arm (rotation axes in D's frame; "Y" = the axis of the preparation pulse, as in the proposal).
ARMS: Dict[str, List[str]] = {
    "R": [],
    "E": ["Y"],
    "XY4": ["X", "Y", "X", "Y"],
    "CPMG8": ["Y"] * 8,
    "XY8": ["X", "Y", "X", "Y", "Y", "X", "Y", "X"],
    "XY16": ["X", "Y", "X", "Y", "Y", "X", "Y", "X", "-X", "-Y", "-X", "-Y", "-Y", "-X", "-Y", "-X"],
    # readout calibration of D in the same timing: D left in |0> (cal0) or given x180 (cal1) instead of Y90, no
    # final pulse; the readout correction of each (amp, tau, prep) uses these two (D's readout depends on A's state).
    "cal0": [],
    "cal1": [],
    # PROPOSED (Columbia, 15 Dec 2026): whole-window arms. Same pulses as above, but the pi centres span the whole idle
    # window [0, tau + t_dep] (tone plus ring-down), so D is not left unprotected while A's resonator empties.
    "XY4w": ["X", "Y", "X", "Y"],
    "XY8w": ["X", "Y", "X", "Y", "Y", "X", "Y", "X"],
    "CPMG8w": ["Y"] * 8,
}
CAL_ARMS = ("cal0", "cal1")
WINDOW_ARMS = ("XY4w", "XY8w", "CPMG8w")  # PROPOSED: arms whose pulses span tau + t_dep (and that skip the t_dep wait)
AXIS_ANGLE = {"X": 0.0, "Y": np.pi / 2, "-X": np.pi, "-Y": -np.pi / 2}
PREPS = ("0", "1", "plus")


class MidParameters(RunnableParameters):
    num_shots: int = 500
    """Shots per (setting, phase)."""
    ancilla_qubit: str = "qA"
    """A: the qubit that is read out during the window."""
    data_qubit: str = "qD"
    """D: the qubit under DD, scored at the end."""
    taus_ns: List[int] = [192, 320, 512, 704, 1024]
    """Readout length = window tau (ns), multiples of 4 ns. A (arm, tau) whose pi pulses overlap (tau / n < t_pi) or
    whose centres tau (k - 1/2) / n - t_pi / 2 fall off the 1 ns grid is skipped (listed in the log)."""
    amp_fractions: List[float] = [0.0, 1.0]
    """Readout amplitude a in units of a_cal (the amplitude of A's ancilla_readout_operation). 0 = no tone, same timing."""
    ancilla_readout_operation: str = "readout_square"
    """A's square readout op whose amplitude is a_cal; its integration-weights angle is reused."""
    ancilla_readout_detuning_mhz: float = 0.0
    """Control (ii): shift A's readout tone by this much (config change, no in-loop update_frequency)."""
    arms: List[Literal["R", "E", "XY4", "CPMG8", "XY8", "XY16", "XY4w", "XY8w", "CPMG8w"]] = ["R", "E", "XY4", "CPMG8"]
    custom_arms: Dict[str, Dict[str, List]] = {}
    """PROPOSED: extra whole-window arms with explicit pi centres, e.g. an optimized schedule:
    {"OPT8w": {"axes": ["X", "Y", ...], "centres_ns": {"4416": [c1, ..., c8]}}}; centres in ns from t = 0 (start of A's
    tone) within [0, tau + t_dep], one list per tau (str key). Pulse starts must fall on the 1 ns grid."""
    ancilla_preps: List[Literal["0", "1", "plus"]] = ["0", "1"]
    num_phases: int = 12
    """phi of the final X90 on D: num_phases values in [0, 2 pi)."""
    t_dep_ns: int = 400
    """Ring-down wait after the readout pulse, same in every arm and for a = 0 (chip 1: ~5 / kappa = 400 ns)."""
    data_readout_operation: str = "readout"
    settings_seed: int = 1234
    """The settings are played in a seeded random order inside each shot (drift averaging); None keeps the order."""
    save_single_shots: bool = True
    """Stream A's I/Q and D's state per shot, for post-selection on A's outcome."""
    readout_calibration_arms: bool = True
    """Add arms cal0 / cal1 for every (amp, tau, prep): D's confusion matrix in the experiment's own timing and A state,
    used for the readout correction (else the state's confusion matrix of D)."""


class Parameters(NodeParameters, CommonNodeParameters, MidParameters, QubitsExperimentNodeParameters):
    pass


def all_arms(p: MidParameters) -> List[str]:
    """The experiment arms plus cal0 / cal1 if readout_calibration_arms."""
    return (list(p.arms) + list(getattr(p, "custom_arms", None) or {})
            + ([a for a in CAL_ARMS if a not in p.arms] if p.readout_calibration_arms else []))


def settings_grid(p: MidParameters, feasible=None) -> List[Tuple[float, int, str, str]]:
    """All (amp_fraction, tau_ns, arm, prep) in product order; with feasible (a set of (arm, tau)), only those."""
    return [(a, t, arm, prep) for a in p.amp_fractions for t in p.taus_ns for arm in all_arms(p)
            for prep in p.ancilla_preps if feasible is None or (arm, t) in feasible]


def play_order(n: int, seed: Optional[int]) -> np.ndarray:
    """Index of the setting played at each position (a permutation)."""
    return np.arange(n) if seed is None else np.random.default_rng(seed).permutation(n)


def pi_centres(arm: str, tau_ns: int, t_dep_ns: int = 0, custom: Optional[Dict] = None) -> List[float]:
    """pi centres span (k - 1/2) / n, k = 1..n, with span = tau (as run) or tau + t_dep (whole-window arms).
    PROPOSED: custom arms take their explicit centres."""
    if custom and arm in custom:
        return [float(c) for c in custom[arm]["centres_ns"][str(tau_ns)]]
    n = len(ARMS[arm])
    span = tau_ns + (t_dep_ns if arm in WINDOW_ARMS else 0)
    return [span * (k - 0.5) / n for k in range(1, n + 1)]


def arm_axes(arm: str, custom: Optional[Dict] = None) -> List[str]:
    return list(custom[arm]["axes"]) if custom and arm in custom else ARMS[arm]


def spans_window(arm: str, custom: Optional[Dict] = None) -> bool:
    """PROPOSED: True if the arm's waveform covers [0, tau + t_dep] (no separate t_dep wait)."""
    return arm in WINDOW_ARMS or bool(custom and arm in custom)


def arm_window(arm: str, tau_ns: int, pi_wave: np.ndarray, t_dep_ns: int = 0,
               custom: Optional[Dict] = None) -> Optional[np.ndarray]:
    """D's whole window [0, tau] as one complex waveform (1 ns samples): the calibrated x180 waveform rotated to each
    pulse's axis, centred at tau (k - 1/2) / n, zeros between. None if the pulses do not fit (overlap or outside the
    window, or a centre off the 1 ns grid). Arm R has no waveform (a plain wait)."""
    axes = arm_axes(arm, custom)
    if not axes:
        return None
    tp = len(pi_wave)
    span = tau_ns + (t_dep_ns if spans_window(arm, custom) else 0)  # PROPOSED: whole-window arms
    w = np.zeros(span, complex)
    prev_end = 0
    for c, ax in zip(pi_centres(arm, tau_ns, t_dep_ns, custom), axes):
        s0 = c - tp / 2
        if abs(s0 - round(s0)) > 1e-9 or s0 < prev_end - 1e-9 or s0 + tp > span + 1e-9:
            return None
        s0 = int(round(s0))
        w[s0:s0 + tp] += pi_wave * np.exp(1j * AXIS_ANGLE[ax])
        prev_end = s0 + tp
    return w


def _copy_pulse(op, **override):
    """A new pulse of the same class with every field value resolved (references followed), with overrides."""
    kw = {}
    for f in fields(op):
        if f.name in ("id", "parent") or f.name.startswith("_") or not f.init:
            continue
        kw[f.name] = getattr(op, f.name)
    kw.update(override)
    return type(op)(**kw)


def add_mid_operations(p: MidParameters, A, D) -> Dict[str, object]:
    """Add, in memory: D's and A's Y90 (a copy of the calibrated x90 with the axis angle + pi/2: x pulse + fixed phase,
    independent of each backend's y90 convention); D's window waveform per feasible (arm, tau) built from the
    calibrated x180 (axes X / Y / -X / -Y = phase 0, pi/2, pi, -pi/2 relative to x180); A's square readout pulse per
    (amplitude, tau); and the optional readout detuning of A. Returns names, the feasible (arm, tau) set, a_cal, and
    what was changed: call remove_mid_operations(info) before the machine is saved, so neither the temporary ops nor
    the detuning reach the state (they are only needed while the config is generated and the program runs)."""
    from quam.components.pulses import SquareReadoutPulse, WaveformPulse

    info = {"win": {}, "ro": {}, "infeasible": [], "added": [], "rf": None}
    for q in (A, D):
        x90 = q.xy.operations["x90"]
        base = float(getattr(x90, "axis_angle", 0.0) or 0.0)
        q.xy.operations["mid_y90"] = _copy_pulse(x90, axis_angle=float(np.angle(np.exp(1j * (base + np.pi / 2)))))
        info["added"].append((q.xy.operations, "mid_y90"))
    pi_wave = np.asarray(D.xy.operations["x180"].calculate_waveform(), complex)
    feasible = set()
    custom = getattr(p, "custom_arms", None) or {}
    for arm in all_arms(p):
        for tau in p.taus_ns:
            if not arm_axes(arm, custom):
                feasible.add((arm, tau))
                continue
            if arm in custom and str(tau) not in custom[arm]["centres_ns"]:
                info["infeasible"].append((arm, tau))
                continue
            w = arm_window(arm, tau, pi_wave, p.t_dep_ns, custom)
            if w is None:
                info["infeasible"].append((arm, tau))
                continue
            name = f"mid_win_{arm}_{tau}"
            D.xy.operations[name] = WaveformPulse(waveform_I=w.real.tolist(), waveform_Q=w.imag.tolist())
            info["added"].append((D.xy.operations, name))
            info["win"][(arm, tau)] = name
            feasible.add((arm, tau))
    info["feasible"] = feasible
    ref = A.resonator.operations[p.ancilla_readout_operation]
    a_cal = float(ref.amplitude)
    iw_angle = float(getattr(ref, "integration_weights_angle", 0.0) or 0.0)
    for i_a, frac in enumerate(p.amp_fractions):
        if frac * a_cal > 0.99:
            raise ValueError(f"readout amplitude {frac} x {a_cal} > 0.99")
        for tau in p.taus_ns:
            name = f"mid_ro_{tau}_{i_a}"
            A.resonator.operations[name] = SquareReadoutPulse(
                length=int(tau), amplitude=float(frac * a_cal), integration_weights_angle=iw_angle,
                digital_marker="ON")
            info["added"].append((A.resonator.operations, name))
            info["ro"][(i_a, tau)] = name
    info["a_cal"] = a_cal
    if p.ancilla_readout_detuning_mhz:
        info["rf"] = (A.resonator, A.resonator.RF_frequency)
        A.resonator.RF_frequency = float(A.resonator.RF_frequency + 1e6 * p.ancilla_readout_detuning_mhz)
    return info


def remove_mid_operations(info) -> None:
    """Undo add_mid_operations on the machine: restore A's readout frequency and delete the temporary ops."""
    if info.get("rf") is not None:
        res, rf0 = info["rf"]
        res.RF_frequency = rf0
        info["rf"] = None
    for ops, name in info.get("added", []):
        if name in ops:
            del ops[name]
    info["added"] = []


def fringe_fit(p0: np.ndarray, phases: np.ndarray, axis: int = -1):
    """Least-squares fit of P0(phi) = 1/2 [1 + C cos(phi - theta)] along `axis`; returns C, theta (rad), offset."""
    p0 = np.moveaxis(np.asarray(p0, float), axis, -1)
    M = np.stack([np.ones_like(phases), np.cos(phases), np.sin(phases)], axis=1)
    coef, *_ = np.linalg.lstsq(M, p0.reshape(-1, len(phases)).T, rcond=None)
    c0, ca, cb = (coef[i].reshape(p0.shape[:-1]) for i in range(3))
    return 2 * np.hypot(ca, cb), np.arctan2(cb, ca), c0


def correct_readout(p0_meas, confusion):
    """Undo D's assignment errors: P(meas 0) = P0 M00 + (1 - P0) M10 (confusion[i][j] = P(meas j | prep i))."""
    m00, m10 = confusion[0][0], confusion[1][0]
    return (np.asarray(p0_meas) - m10) / (m00 - m10)


def ancilla_thresholds(ia: np.ndarray, settings) -> Dict[Tuple[float, int], float]:
    """Per (amp, tau): midpoint between the median I of A prepared in |0> and in |1> (single shots, all arms/phases).
    ia: (shot, phase, position); settings: (amp, tau, arm, prep) per position."""
    out = {}
    for a, t in sorted({(s[0], s[1]) for s in settings}):
        sel = {pr: [i for i, s in enumerate(settings) if s[0] == a and s[1] == t and s[3] == pr] for pr in ("0", "1")}
        if not sel["0"] or not sel["1"] or a == 0:
            continue
        out[(a, t)] = 0.5 * (np.median(ia[:, :, sel["0"]]) + np.median(ia[:, :, sel["1"]]))
    return out


def analyse(ds: xr.Dataset, p: MidParameters, confusion_d) -> xr.Dataset:
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # empty post-selected slices -> NaN
        return _analyse(ds, p, confusion_d)


def _analyse(ds: xr.Dataset, p: MidParameters, confusion_d) -> xr.Dataset:
    """ds: d (phase, position) = P(D=1) averaged, position coords amp/tau/arm/prep; optional d_shots / ia_shots
    (shot, phase, position). Returns C, theta per (amp, tau, arm, prep) (NaN where a setting was not played), raw and
    corrected with D's confusion matrix, C_rel = C / C(a = 0), dtheta, and C post-selected on A's outcome."""
    settings = list(zip(ds.amp.values.tolist(), ds.tau.values.tolist(), ds.arm.values.tolist(), ds.prep.values.tolist()))
    phases = ds.phase.values
    coords = {"amp": list(p.amp_fractions), "tau": list(p.taus_ns), "arm": all_arms(p), "prep": list(p.ancilla_preps)}
    dims = list(coords)
    shape = tuple(len(v) for v in coords.values())

    def idx(s):
        return tuple(coords[k].index(v) for k, v in zip(dims, s))

    p0 = np.full(shape + (len(phases),), np.nan)
    for pos, s in enumerate(settings):
        p0[idx(s)] = 1 - ds["d"].values[:, pos]
    out = xr.Dataset(coords={**coords, "phase": phases})
    out["p0"] = (dims + ["phase"], p0)
    has_cal = all(c in coords["arm"] for c in CAL_ARMS) and all(
        np.isfinite(p0[:, :, coords["arm"].index(c)]).any() for c in CAL_ARMS)
    if has_cal:  # in-situ confusion per (amp, tau, prep): m00 = P(meas 0 | D 0), m10 = P(meas 0 | D 1)
        m00 = np.nanmean(p0[:, :, coords["arm"].index("cal0")], axis=-1)[:, :, None, :, None]
        m10 = np.nanmean(p0[:, :, coords["arm"].index("cal1")], axis=-1)[:, :, None, :, None]
        out["M00"] = (["amp", "tau", "prep"], m00[:, :, 0, :, 0])
        out["M10"] = (["amp", "tau", "prep"], m10[:, :, 0, :, 0])
        p0c = (p0 - m10) / (m00 - m10)
    else:
        p0c = correct_readout(p0, confusion_d)
    for tag, arr in (("raw", p0), ("corr", p0c), ("corr_state", correct_readout(p0, confusion_d))):
        C, th, _ = fringe_fit(np.nan_to_num(arr, nan=0.5), phases)
        ok = np.isfinite(arr).all(axis=-1)
        out[f"C_{tag}"] = (dims, np.where(ok, C, np.nan))
        out[f"theta_{tag}"] = (dims, np.where(ok, th, np.nan))
    if 0.0 in p.amp_fractions:
        i0 = list(p.amp_fractions).index(0.0)
        out["C_rel"] = out["C_corr"] / out["C_corr"].isel(amp=i0)
        out["dtheta"] = (dims, np.angle(np.exp(1j * (out["theta_corr"] - out["theta_corr"].isel(amp=i0)).values)))
    if "ia_shots" in ds and "1" in p.ancilla_preps and "0" in p.ancilla_preps:
        ia = ds["ia_shots"].values
        dsh = ds["d_shots"].values
        thr = ancilla_thresholds(ia, settings)
        cond = np.full(shape + (2, len(phases)), np.nan)
        frac_a1 = np.full(shape, np.nan)
        for pos, s in enumerate(settings):
            if (s[0], s[1]) not in thr:
                continue
            a_st = ia[:, :, pos] > thr[(s[0], s[1])]
            frac_a1[idx(s)] = a_st.mean()
            for k, sel in enumerate((~a_st, a_st)):
                n = sel.sum(axis=0)
                with np.errstate(invalid="ignore", divide="ignore"):
                    cond[idx(s) + (k,)] = 1 - (dsh[:, :, pos] * sel).sum(axis=0) / n
        out["P_A1"] = (dims, frac_a1)
        out = out.assign_coords(a_out=[0, 1])
        out["p0_cond"] = (dims + ["a_out", "phase"], cond)
        if has_cal:
            c00 = np.nanmean(cond[:, :, coords["arm"].index("cal0")], axis=-1)[:, :, None, :, :, None]
            c10 = np.nanmean(cond[:, :, coords["arm"].index("cal1")], axis=-1)[:, :, None, :, :, None]
            corr = (cond - c10) / (c00 - c10)
        else:
            corr = correct_readout(cond, confusion_d)
        C, th, _ = fringe_fit(np.nan_to_num(corr, nan=0.5), phases)
        ok = np.isfinite(corr).all(axis=-1)
        out["C_cond"] = (dims + ["a_out"], np.where(ok, C, np.nan))
        out["theta_cond"] = (dims + ["a_out"], np.where(ok, th, np.nan))
        out.attrs["ancilla_thresholds"] = str({f"{a}_{t}": v for (a, t), v in thr.items()})
    return out


__all__ = ["Parameters", "MidParameters", "ARMS", "CAL_ARMS", "all_arms", "remove_mid_operations", "settings_grid", "play_order", "pi_centres", "arm_window",
           "add_mid_operations", "fringe_fit", "correct_readout", "analyse"]
