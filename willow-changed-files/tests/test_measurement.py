"""Tests for ddopt.measurement (measurement-window detuning on the data qubit)."""
import math

import numpy as np
import pytest

from ddopt import sequences
from ddopt.contracts import NoiseModel, SimulationConfig
from ddopt.measurement import (MeasurementWindow, ancilla_occupation, measurement_detuning,
                               photon_number, state_fidelity_plus)
from ddopt.simulator import simulate, time_grid

TP = 2 * math.pi


def test_validate_rejects_bad_state():
    with pytest.raises(ValueError):
        MeasurementWindow(ancilla_state="2").validate()


def test_static_ancilla_states():
    t = time_grid(0.7e-6, 1e-9)
    rng = np.random.default_rng(0)
    assert ancilla_occupation(MeasurementWindow("0"), t, 50, rng).max() == 0
    assert ancilla_occupation(MeasurementWindow("1"), t, 50, rng).min() == 1
    p = ancilla_occupation(MeasurementWindow("+"), t, 20000, rng)[:, 0].mean()
    assert abs(p - 0.5) < 0.02


def test_ancilla_decay_matches_rate():
    t = time_grid(1e-6, 1e-9)
    mw = MeasurementWindow("1", T1_anc=math.inf, gamma_mit_down=1 / 2e-6)
    occ = ancilla_occupation(mw, t, 20000, np.random.default_rng(1))
    assert abs(occ[:, -1].mean() - math.exp(-0.5)) < 0.015


def test_photon_number_and_rates():
    mw = MeasurementWindow(gamma_m=1e5)
    assert math.isclose(8 * mw.chi**2 * mw.nbar / mw.kappa, 1e5)
    assert math.isclose(mw.stark_shift, 2 * mw.chi * mw.nbar)
    nb = photon_number(mw, np.array([0.0, 10e-6]), np.array([0.0]))
    assert nb[0, 0] == 0 and math.isclose(nb[0, 1], mw.nbar, rel_tol=1e-9)


def test_zz_static_shift_value():
    t = time_grid(0.5e-6, 1e-9)
    mw = MeasurementWindow("1", zz=TP * 100e3)
    d = measurement_detuning(mw, t, 4, np.random.default_rng(2))
    assert np.allclose(d, TP * 100e3)


def test_shot_noise_dephasing_rate_long_time():
    """Free evolution, steady state (long window >> 2/kappa): <cos phi> ~ exp(-gamma_m T)."""
    T = 3e-6
    t = time_grid(T, 1e-9)
    mw = MeasurementWindow(gamma_m=3e5)
    d, parts = measurement_detuning(mw, t, 4000, np.random.default_rng(3), return_parts=True)
    shot = parts["shot"]
    phi = np.trapezoid(shot, t, axis=1)
    W = np.cos(phi).mean()
    # ring-up (~2/kappa = 64 ns) and finite-T corrections are small; allow 15 % in the exponent
    assert abs(-math.log(W) / (mw.gamma_m * T) - 1) < 0.15


def test_echo_removes_static_zz_in_simulator():
    T = 0.7e-6
    t = time_grid(T, 1e-9)
    mw = MeasurementWindow("1", zz=TP * 300e3)
    d = measurement_detuning(mw, t, 8, np.random.default_rng(4))
    cfg = SimulationConfig(n_traj=8, include_T1=False)
    nm = NoiseModel()
    free = simulate(sequences.free(T), nm, cfg, delta_traj=d, t_grid=t)
    echo = simulate(sequences.hahn(T, 0.0), nm, cfg, delta_traj=d, t_grid=t)
    assert free.infidelity > 0.1 and echo.infidelity < 1e-10


def test_state_fidelity_plus_identity():
    R = np.eye(4)
    assert math.isclose(state_fidelity_plus(R, np.eye(2)), 1.0)
    R[1, 1] = R[2, 2] = 0.8
    assert math.isclose(state_fidelity_plus(R, np.eye(2)), 0.9)
