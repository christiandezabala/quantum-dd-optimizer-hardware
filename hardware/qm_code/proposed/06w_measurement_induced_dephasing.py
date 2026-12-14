# %% {Imports}
import time

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from qm.qua import *

from qualang_tools.multi_user import qm_session
from qualang_tools.results import fetching_tool, progress_counter

from iqcc_calibration_tools.qualibrate_config.qualibrate.node import QualibrationNode
from quam_builder.architecture.superconducting.qpu import FluxTunableQuam as Quam
from calibration_utils.measurement_induced_dephasing import (
    ARMS, CAL_ARMS, Parameters, add_mid_operations, all_arms, remove_mid_operations, analyse, pi_centres, play_order, settings_grid,
    spans_window,  # PROPOSED
)
from qualibration_libs.runtime import simulate_and_plot


# %% {Description}
description = """
        MEASUREMENT-INDUCED DEPHASING OF A DATA QUBIT DURING A NEIGHBOUR'S READOUT
Per shot and setting (a, tau, arm, A prep), all settings in a seeded random order inside each shot:

    A: reset - prep (identity | x180 | Y90) -|- measure(square, amplitude a x a_cal, length tau) -----------
    D: reset - Y90 -------------------------|- arm during [0, tau] - wait t_dep - X90(phi) - readout D
                                           t = 0
Arms: R (none), E (Y180 at tau/2), XY4 (XYXY), CPMG8 (8 x Y180), XY8, XY16; pi centres at tau (k - 1/2) / n. D's
whole window is ONE waveform per (arm, tau), built from the calibrated x180 rotated to each pulse's axis (1 ns
placement, no real-time waits, gap-free); (arm, tau) pairs whose pulses would overlap are skipped. Every Y rotation
is an x pulse with a fixed phase (no backend y90 convention); "Y" is the axis of D's preparation pulse, as in the
proposal. a = 0 plays an
amplitude-0 readout op with the same timing. The window (preps, A's readout, D's arm, t_dep, final X90) runs under
strict_timing_. phi is swept in real time (num_phases values in [0, 2 pi)).
Saved: P(D=1) per (phase, setting) and, per shot, A's I/Q and D's state (post-selection on A's outcome, with a
threshold per (a, tau) from A's |0>/|1> preparations). Analysis: P0 = 1/2 [1 + C cos(phi - theta)] per setting, raw
and corrected with D's confusion matrix; C_rel = C / C(a = 0); post-selected C on A's outcome.
Control (ii): ancilla_readout_detuning_mhz shifts A's tone (config change). readout_calibration_arms adds cal0 / cal1 (D left
in |0> or given x180 instead of Y90, no final pulse) for every (a, tau, A prep): D's readout depends on A's state
(chip 1: D's |1> reads as |0> ~45 % with A in |1>), so each setting is corrected with its own matrix.

State update: none.
"""


node = QualibrationNode[Parameters, Quam](
    name="06w_measurement_induced_dephasing", description=description, parameters=Parameters()
)


@node.run_action(skip_if=node.modes.external)
def custom_param(node: QualibrationNode[Parameters, Quam]):
    node.parameters.qubits = [node.parameters.ancilla_qubit, node.parameters.data_qubit]


node.machine = node.load_quam()


# %% {Create_QUA_program}
@node.run_action(skip_if=node.parameters.load_data_id is not None)
def create_qua_program(node: QualibrationNode[Parameters, Quam]):
    p = node.parameters
    A = node.machine.qubits[p.ancilla_qubit]
    D = node.machine.qubits[p.data_qubit]
    node.namespace["qubits"] = [A, D]
    info = add_mid_operations(p, A, D)
    node.namespace["mid_changes"] = info  # undone in save_results, before the machine is saved
    node.namespace["mid_info"] = {"a_cal": info["a_cal"]}
    l_d = int(D.xy.operations["mid_y90"].length)
    l_x180_d = int(D.xy.operations["x180"].length)
    l_x90_d = int(D.xy.operations["x90"].length)
    l_prep = {"0": 0, "1": int(A.xy.operations["x180"].length), "plus": int(A.xy.operations["mid_y90"].length)}
    pre = max([l_d] + [l_prep[pr] for pr in p.ancilla_preps] + ([l_x180_d] if p.readout_calibration_arms else []))
    if pre % 4 or p.t_dep_ns % 4 or p.t_dep_ns < 16 or any(t % 4 for t in p.taus_ns):
        raise ValueError("prep lengths, t_dep and taus must be multiples of 4 ns (t_dep >= 16 ns)")
    # A.xy and A.resonator on one core (one thread, as on chip 1): their commands run in sequence, so A's prep is
    # padded to `pre` on A.xy and the readout starts right after it; on separate cores the resonator waits `pre`.
    a_shared_core = getattr(A.xy, "core", None) is not None and getattr(A.xy, "core", None) == getattr(
        A.resonator, "core", None)
    node.namespace["ancilla_shared_core"] = a_shared_core
    self_mode = A.name == D.name
    if self_mode and (list(p.arms) != ["R"] or list(p.ancilla_preps) != ["0"] or p.readout_calibration_arms):
        raise ValueError("ancilla_qubit == data_qubit (control iv, A's own Stark shift / n-bar): "
                         "use arms=['R'], ancilla_preps=['0'], readout_calibration_arms=false")
    settings = settings_grid(p, info["feasible"])
    if info["infeasible"]:
        print("06w: skipped (pulses do not fit):", info["infeasible"])
    node.namespace["infeasible"] = [list(x) for x in info["infeasible"]]
    order = play_order(len(settings), p.settings_seed)
    custom = p.custom_arms or {}
    node.namespace["pi_centres_ns"] = {f"{arm}_{tau}": pi_centres(arm, tau, p.t_dep_ns, custom)
                                       for arm, tau in info["feasible"]}
    phases = np.arange(p.num_phases) / p.num_phases  # turns
    node.namespace["sweep_axes"] = {"phase": 2 * np.pi * phases, "position": np.arange(len(settings))}
    node.namespace["settings"], node.namespace["order"] = settings, order
    thr_d = float(D.resonator.operations[p.data_readout_operation].threshold)
    depl_cc = max(4, int(D.resonator.depletion_time) // 4)
    rows = []
    for pos, i in enumerate(order):
        a, tau, arm, prep = settings[i]
        rows.append((pos, i, a, tau, arm, prep))
    node.namespace["play_table"] = rows
    t_block_ns = (max(float(getattr(q, "thermalization_time", 0) or 0) for q in (A, D)) + pre + max(p.taus_ns)
                  + p.t_dep_ns + float(D.resonator.operations[p.data_readout_operation].length) + 4 * depl_cc)
    est_s = t_block_ns * 1e-9 * len(settings) * p.num_phases * p.num_shots
    node.namespace["estimated_run_s"] = est_s
    print(f"06w: {len(settings)} settings x {p.num_phases} phases x {p.num_shots} shots, "
          f"~{est_s:.0f} s (block <= {t_block_ns / 1e3:.1f} us); a_cal = {info['a_cal']:.5f}")

    with program() as node.namespace["qua_program"]:
        n = declare(int)
        n_st = declare_stream()
        ph = declare(fixed)
        IA, QA, ID, QD = declare(fixed), declare(fixed), declare(fixed), declare(fixed)
        sD = declare(int)
        d_st, ia_st, qa_st = declare_stream(), declare_stream(), declare_stream()

        for q in (A, D):
            node.machine.initialize_qpu(target=q)
        align()

        with for_(n, 0, n < p.num_shots, n + 1):
            save(n, n_st)
            with for_each_(ph, phases.tolist()):
                for pos, i, a, tau, arm, prep in rows:
                    i_a = p.amp_fractions.index(a)
                    reset_frame(D.xy.name)
                    A.reset(p.reset_type, p.simulate)
                    if not self_mode:
                        D.reset(p.reset_type, p.simulate)
                    align()
                    if self_mode:  # Ramsey on A with its own readout tone during [0, tau]
                        with strict_timing_():
                            D.xy.play("mid_y90")
                            if not a_shared_core:
                                A.resonator.wait(l_d // 4)
                            A.resonator.measure(info["ro"][(i_a, tau)], qua_vars=(IA, QA))
                            # shared core: the xy thread resumes after the readout; else it waits through it
                            D.xy.wait((p.t_dep_ns if a_shared_core else tau + p.t_dep_ns) // 4)
                            frame_rotation_2pi(ph, D.xy.name)
                            D.xy.play("x90")
                    else:
                        with strict_timing_():
                            # preparations end together at t = 0, where A's readout starts
                            if prep == "0":
                                A.xy.wait(pre // 4)
                            else:
                                if pre > l_prep[prep]:
                                    A.xy.wait((pre - l_prep[prep]) // 4)
                                A.xy.play("x180" if prep == "1" else "mid_y90")
                            if arm == "cal0":
                                D.xy.wait(pre // 4)
                            elif arm == "cal1":
                                if pre > l_x180_d:
                                    D.xy.wait((pre - l_x180_d) // 4)
                                D.xy.play("x180")
                            else:
                                if pre > l_d:
                                    D.xy.wait((pre - l_d) // 4)
                                D.xy.play("mid_y90")
                            if not a_shared_core:  # on a shared core the resonator already follows A.xy's prep
                                A.resonator.wait(pre // 4)
                            A.resonator.measure(info["ro"][(i_a, tau)], qua_vars=(IA, QA))
                            if (arm, tau) in info["win"]:
                                D.xy.play(info["win"][(arm, tau)])
                            else:
                                D.xy.wait(tau // 4)
                            if not spans_window(arm, custom):  # PROPOSED: whole-window arms already cover t_dep
                                D.xy.wait(p.t_dep_ns // 4)
                            if arm in CAL_ARMS:
                                D.xy.wait(l_x90_d // 4)
                            else:
                                frame_rotation_2pi(ph, D.xy.name)
                                D.xy.play("x90")
                    align(D.xy.name, D.resonator.name)
                    D.resonator.measure(p.data_readout_operation, qua_vars=(ID, QD))
                    assign(sD, Cast.to_int(ID > thr_d))
                    D.resonator.wait(depl_cc)
                    save(sD, d_st)
                    if p.save_single_shots:
                        save(IA, ia_st)
                        save(QA, qa_st)

        with stream_processing():
            n_st.save("n")
            shape = (p.num_phases, len(settings))
            d_st.buffer(*shape).average().save("d")
            if p.save_single_shots:
                d_st.buffer(*shape).save_all("d_shots")
                ia_st.buffer(*shape).save_all("ia_shots")
                qa_st.buffer(*shape).save_all("qa_shots")
                ia_st.buffer(*shape).average().save("ia")


# %% {Simulate}
@node.run_action(skip_if=node.parameters.load_data_id is not None or not node.parameters.simulate)
def simulate_qua_program(node: QualibrationNode[Parameters, Quam]):
    qmm = node.machine.connect()
    config = node.machine.generate_config()
    samples, fig, wf_report = simulate_and_plot(qmm, config, node.namespace["qua_program"], node.parameters)
    node.results["simulation"] = {"figure": fig, "wf_report": wf_report, "samples": samples}


# %% {Execute}
@node.run_action(skip_if=node.parameters.load_data_id is not None or node.parameters.simulate)
def execute_qua_program(node: QualibrationNode[Parameters, Quam]):
    p = node.parameters
    qmm = node.machine.connect()
    config = node.machine.generate_config()
    keys = ["d"] + (["d_shots", "ia_shots", "qa_shots", "ia"] if p.save_single_shots else [])
    with qm_session(qmm, config, timeout=p.timeout) as qm:
        node.namespace["job"] = job = qm.execute(node.namespace["qua_program"])
        live = fetching_tool(job, data_list=["n"], mode="live")
        t0 = time.time()
        while live.is_processing():
            n_done = live.fetch_all()[0]
            progress_counter(n_done, p.num_shots, start_time=t0)
            time.sleep(2)
        values = fetching_tool(job, data_list=keys, mode="wait_for_all").fetch_all()
        node.log(job.execution_report())
    ax = node.namespace["sweep_axes"]
    data = dict(zip(keys, values))
    ds = xr.Dataset(coords={"phase": ax["phase"], "position": ax["position"]})
    nph, npos = len(ax["phase"]), len(ax["position"])
    ds["d"] = (("phase", "position"), np.asarray(data["d"]).reshape(nph, npos))
    if p.save_single_shots:
        for k in ("d_shots", "ia_shots", "qa_shots"):  # save_all of a buffer: (shots, 1, phase, position)
            ds[k] = (("shot", "phase", "position"), np.asarray(data[k]).reshape(-1, nph, npos))
        ds["ia"] = (("phase", "position"), np.asarray(data["ia"]).reshape(nph, npos))
    rows = node.namespace["play_table"]
    ds = ds.assign_coords(
        amp=("position", [r[2] for r in rows]), tau=("position", [r[3] for r in rows]),
        arm=("position", [r[4] for r in rows]), prep=("position", [r[5] for r in rows]))
    node.results["ds_raw"] = ds


# %% {Load_historical_data}
@node.run_action(skip_if=node.parameters.load_data_id is None)
def load_data(node: QualibrationNode[Parameters, Quam]):
    load_data_id = node.parameters.load_data_id
    node.load_from_id(node.parameters.load_data_id)
    node.parameters.load_data_id = load_data_id
    node.namespace["qubits"] = [node.machine.qubits[q] for q in node.parameters.qubits]


# %% {Analyse_data}
@node.run_action(skip_if=node.parameters.simulate)
def analyse_data(node: QualibrationNode[Parameters, Quam]):
    p = node.parameters
    D = node.machine.qubits[p.data_qubit]
    fit = analyse(node.results["ds_raw"], p, D.resonator.confusion_matrix)
    node.results["ds_fit"] = fit
    summary = {}
    for v in ("C_corr", "theta_corr", "C_rel", "dtheta", "P_A1"):
        if v in fit:
            summary[v] = fit[v].to_dict()["data"]
    node.results["fit_results"] = {"coords": {k: list(map(str, fit[k].values)) for k in ("amp", "tau", "arm", "prep")},
                                   **summary}
    node.outcomes = {q: "successful" for q in p.qubits}


# %% {Plot_data}
@node.run_action(skip_if=node.parameters.simulate)
def plot_data(node: QualibrationNode[Parameters, Quam]):
    p = node.parameters
    fit = node.results["ds_fit"]
    taus = np.asarray(p.taus_ns)
    preps = list(p.ancilla_preps)
    colors = {"R": "#888888", "E": "#1f77b4", "XY4": "#ff7f0e", "CPMG8": "#2ca02c", "XY8": "#9467bd", "XY16": "#8c564b"}
    styles = ["-", "--", ":", "-.", (0, (1, 3)), (0, (5, 2, 1, 2))]
    fig, axes = plt.subplots(2, len(preps), figsize=(5.2 * len(preps), 7.5), squeeze=False)
    for j, prep in enumerate(preps):
        ax = axes[0, j]
        for arm in [x for x in p.arms if x not in CAL_ARMS]:
            for k, a in enumerate(p.amp_fractions):
                ax.plot(taus, fit["C_corr"].sel(arm=arm, prep=prep, amp=a).values, marker="o", ms=3,
                        ls=styles[k % len(styles)], color=colors.get(arm, "k"),
                        label=f"{arm}, a={a:g}" if j == 0 else None)
        ax.set_title(f"D fringe amplitude, A prep |{prep}>")
        ax.set_xlabel("readout length tau (ns)")
        ax.set_ylabel("C (readout-corrected)")
        ax.grid(alpha=0.3)
        ax = axes[1, j]
        for k, a in enumerate(p.amp_fractions):
            th = np.unwrap(fit["theta_corr"].sel(arm="R", prep=prep, amp=a).values) if "R" in p.arms else None
            if th is not None:
                ax.plot(taus, th, marker="o", ms=3, ls=styles[k % len(styles)],
                        color="#1f4e9c", label=f"a={a:g}")
        ax.set_title(f"Ramsey phase theta, A prep |{prep}>")
        ax.set_xlabel("readout length tau (ns)")
        ax.set_ylabel("theta (rad)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    axes[0, 0].legend(fontsize=6, ncol=2)
    fig.suptitle(f"06w A={p.ancilla_qubit} D={p.data_qubit}, t_dep {p.t_dep_ns} ns, detuning "
                 f"{p.ancilla_readout_detuning_mhz:g} MHz | {node.date_time} GMT+{node.time_zone} #{node.node_id}",
                 fontsize=10)
    fig.tight_layout()
    plt.show()
    node.results["figures"] = {"fringes": fig}


# %% {Save_results}
@node.run_action()
def save_results(node: QualibrationNode[Parameters, Quam]):
    # the temporary ops and A's readout detuning only exist for this program: never save them into the state
    if "mid_changes" in node.namespace:
        remove_mid_operations(node.namespace["mid_changes"])
    node.save()
