"""Willow-referenced measurement-window experiments (docs/WILLOW_MEASUREMENT_WINDOW.md).

Data qubit D idles with DD while the ancilla A is measured; the measurement starts at t = 0 and
the whole DD window [0, T] runs during it. Writes ONE immutable results/<run_id>/ per experiment.

Experiments (``--exp``):
  calibrate   print the 1/f amplitude that reproduces T2,CPMG = 89 us with T1 = 68 us
  window      old 2 us window vs Willow 0.7 us window (1/f + T1 only)          [CMA-ES at n=4,8]
  one_over_f  0.7 us window, 1/f amplitude swept x{0.1..30} of the Willow value [CMA-ES at n=4,8]
  zz          residual ZZ x ancilla state x measurement-induced ancilla transitions
              [CMA-ES at the configured subset]
  mid         readout-crosstalk measurement-induced dephasing rate gamma_m swept [CMA-ES at n=4,8]
  mid_hw      predicted signal of the proposed hardware experiment (Ramsey / echo / XY4 / CPMG-8
              contrast and phase vs readout length and gamma_m); no optimisation

Usage: python scripts/run_willow.py --exp zz [--workers 2] [--max-evals 800] [--T 2e-6]
(--T runs a sweep with another window, e.g. the original 2 us one; run names get a _T2us tag)
"""
import argparse
import dataclasses
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from ddopt import filters, noise as noisemod, sequences  # noqa: E402
from ddopt.evaluation import DD_FAMILIES, canonical_baselines, pooled_comparison  # noqa: E402
from ddopt.measurement import MeasurementWindow, measurement_detuning, state_fidelity_plus  # noqa: E402
from ddopt.optimizer import draws_fingerprint, optimize, simulate_on_draws  # noqa: E402
from ddopt.provenance import git_state, run_manifest, write_run  # noqa: E402
from ddopt.scenarios import load_scenario, scenario_noise, sim_config  # noqa: E402
from ddopt.sequences import ideal_unitary  # noqa: E402

TWO_PI = 2 * math.pi
CFG_NAME = "willow_measurement"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def willow_noise(cfg, scale=1.0):
    nz = scenario_noise(cfg)
    comps = tuple(dataclasses.replace(c, params={**c.params, "A": c.params["A"] * scale}) for c in nz.components)
    return dataclasses.replace(nz, components=comps)


def make_mw(cfg, **kw) -> MeasurementWindow:
    d = dict(cfg["measurement_defaults"])
    d.update(kw)
    return MeasurementWindow(**d)


def draws(cfg, T, seed, n_traj, *, scale=1.0, mw=None):
    """Frozen draws = Willow 1/f (scaled) + control errors (simulator stream) + measurement detuning
    (independent stream ``default_rng([seed, 7777])``) on the same grid."""
    from ddopt.simulator import frozen_draws

    nz = willow_noise(cfg, scale)
    sc = sim_config(cfg, seed=int(seed), n_traj=int(n_traj))
    d = frozen_draws(nz, T, sc)
    if mw is not None:
        rng = np.random.default_rng([int(seed), 7777])
        d["delta"] = d["delta"] + measurement_detuning(mw, d["t"], int(n_traj), rng)
    return nz, sc, d


def _err_ptm(channel_ptm, U_target):
    from ddopt.simulator import _unitary_ptm

    return _unitary_ptm(np.asarray(U_target, complex)).T @ np.asarray(channel_ptm, float)


def plus_phase(channel_ptm, U_target):
    """Rotation (rad) of the |+x> Bloch vector about z relative to the target (Ramsey phase)."""
    E = _err_ptm(channel_ptm, U_target)
    return float(math.atan2(E[2, 1], E[1, 1]))


def plus_coherence(channel_ptm, U_target):
    """Length of the equatorial Bloch vector of |+x> after the window: what a phase-swept final
    pi/2 pulse (fringe amplitude) measures, independent of the deterministic Stark phase."""
    E = _err_ptm(channel_ptm, U_target)
    return float(math.hypot(E[1, 1], E[2, 1]))


def score(seq, nz, sc, d):
    r = simulate_on_draws(seq, nz, sc, d, return_per_traj=True)
    U = ideal_unitary(seq)
    return {"infidelity": r.infidelity, "stderr": r.infidelity_stderr,
            "F_plus": state_fidelity_plus(r.channel_ptm, U), "phase_plus": plus_phase(r.channel_ptm, U),
            "coherence_plus": plus_coherence(r.channel_ptm, U),
            "per_traj": np.asarray(r.per_traj_infidelity)}


def run_condition(cfg, label, T, n, *, scale=1.0, mw=None, do_opt=False, max_evals=800):
    """Training-only baseline selection (+ optional CMA-ES), then paired held-out evaluation."""
    t0 = time.time()
    s = cfg["seeds"]
    w = cfg["window"]
    width, guard, grid = w["width"], w["guard"], w["dt_grid"]
    tr, op = s["train"][0], s["optimizer"][0]
    omitted = {}
    seqs = canonical_baselines(n, T, width, guard=guard, dt_grid=grid, omitted=omitted)
    nz, sc_tr, dtr = draws(cfg, T, tr, s["n_traj_train"], scale=scale, mw=mw)
    train = {k: simulate_on_draws(q, nz, sc_tr, dtr).infidelity for k, q in seqs.items()}
    elig = [k for k in DD_FAMILIES if k in train]
    selected = min(elig, key=lambda k: (train[k], elig.index(k)))
    opt_info = None
    if do_opt:
        res = optimize(n, T, width, nz, sc_tr, mode=cfg["optimizer"]["mode"], train_draws=dtr,
                       sigma0=cfg["optimizer"]["sigma0"], max_evals=max_evals, seed=int(op), guard=guard,
                       dt_grid=grid, train_seeds=[int(tr)])
        seqs["optimized"] = res.best_sequence
        opt_info = {"best_train_infidelity": res.best_train_infidelity,
                    "start_train_infidelity": res.provenance["start_train_infidelity"],
                    "n_evaluations": res.n_evaluations, "best_sequence": res.best_sequence.to_dict(),
                    "train_draws_sha256": res.provenance["train_draws_sha256"]}
    test = {k: {} for k in seqs}
    fps = {}
    for ts in s["test"]:
        assert ts not in (tr, op)
        nz, sc, d = draws(cfg, T, ts, s["n_traj_test"], scale=scale, mw=mw)
        fps[str(ts)] = draws_fingerprint(d)
        for k, q in seqs.items():
            test[k][ts] = score(q, nz, sc, d)
    summ = {}
    for k in seqs:
        vals = [test[k][ts] for ts in s["test"]]
        summ[k] = {"infidelity": float(np.mean([v["infidelity"] for v in vals])),
                   "infidelity_per_seed": [v["infidelity"] for v in vals],
                   "F_plus": float(np.mean([v["F_plus"] for v in vals])),
                   "phase_plus": float(np.mean([v["phase_plus"] for v in vals]))}
    comp = None
    if do_opt:
        rng = np.random.default_rng(s["bootstrap"])
        comp = pooled_comparison([test[selected][ts]["per_traj"] for ts in s["test"]],
                                 [test["optimized"][ts]["per_traj"] for ts in s["test"]], 2000, rng)
        comp["convention"] = "a = selected canonical baseline, b = optimized; ratio = eps_base/eps_opt"
    out = {"label": label, "T": T, "n": n, "onef_scale": scale,
           "measurement": None if mw is None else mw.to_dict(),
           "baselines_omitted": omitted, "train": train, "selected_baseline": selected,
           "optimization": opt_info, "test_summary": summ, "comparison_opt_vs_selected": comp,
           "test_draws_sha256": fps, "wall_s": time.time() - t0}
    tag = "" if comp is None else f" ratio={comp['ratio']:.3f} {[round(x, 3) for x in comp['ratio_ci']]}"
    print(f"{label:38s} n={n:2d} sel={selected:4s} eps_sel={summ[selected]['infidelity']:.3e}"
          f" eps_free={summ['free']['infidelity']:.3e}{tag} ({out['wall_s']:.0f}s)", flush=True)
    return out


def _job(a):
    return run_condition(*a[0], **a[1])


# ---------------------------------------------------------------------------
# experiments
# ---------------------------------------------------------------------------


def jobs_window(cfg, me):
    w = cfg["window"]
    return [((cfg, f"window T={T*1e6:g}us", T, n), dict(do_opt=n in (4, 8), max_evals=me))
            for T in (w["T_old"], w["T"]) for n in w["n_values"]]


def jobs_one_over_f(cfg, me):
    w = cfg["window"]
    return [((cfg, f"1/f x{sc:g}", w["T"], n), dict(scale=sc, do_opt=n in (4, 8), max_evals=me))
            for sc in cfg["sweeps"]["one_over_f_scale"] for n in w["n_values"]]


def jobs_zz(cfg, me):
    w, sw = cfg["window"], cfg["sweeps"]
    opt_set = {(float(z), st, m) for z, st, m in cfg["optimize_at"]["zz"]}
    jobs = []
    for mit, rates in sw["mit"].items():
        for st in sw["ancilla_states"]:
            for z in sw["zz_hz"]:
                mw = make_mw(cfg, ancilla_state=st, zz=TWO_PI * z, **rates)
                for n in w["n_values"]:
                    opt = (float(z), st, mit) in opt_set and n in cfg["optimize_at"]["n"]
                    jobs.append(((cfg, f"zz={z/1e3:g}kHz anc={st} mit={mit}", w["T"], n),
                                 dict(mw=mw, do_opt=opt, max_evals=me)))
    return jobs


def jobs_mid(cfg, me):
    w = cfg["window"]
    return [((cfg, f"mid gamma_m={g:g}/s", w["T"], n), dict(mw=make_mw(cfg, gamma_m=g), do_opt=n in (4, 8),
                                                             max_evals=me))
            for g in cfg["sweeps"]["gamma_m"] for n in w["n_values"]]


def run_mid_hw(cfg):
    """Predicted |+x> contrast and Ramsey phase for the proposed hardware experiment."""
    s = cfg["seeds"]
    w = cfg["window"]
    out = []
    for g in cfg["sweeps"]["gamma_m"]:
        mw = make_mw(cfg, gamma_m=g)
        for tau_ns in cfg["sweeps"]["mid_tau_ns"]:
            if tau_ns == 0:
                continue
            T = tau_ns * 1e-9
            arms = {"ramsey": lambda: sequences.free(T, guard=w["guard"], dt_grid=w["dt_grid"]),
                    "echo": lambda: sequences.hahn(T, w["width"], guard=w["guard"], dt_grid=w["dt_grid"]),
                    "xy4": lambda: sequences.xy4(4, T, w["width"], guard=w["guard"], dt_grid=w["dt_grid"]),
                    "cpmg8": lambda: sequences.cpmg(8, T, w["width"], guard=w["guard"], dt_grid=w["dt_grid"])}
            row = {"gamma_m": g, "tau": T, "nbar": mw.nbar, "stark_rad_s": mw.stark_shift, "arms": {}}
            seqs = {}
            for k, b in arms.items():
                try:
                    seqs[k] = b()
                except ValueError as exc:
                    row["arms"][k] = {"infeasible": str(exc)}
            nz, sc, d = draws(cfg, T, s["test"][0], s["n_traj_test"], mw=mw)
            for k, q in seqs.items():
                r = score(q, nz, sc, d)
                row["arms"][k] = {"F_plus": r["F_plus"], "contrast": 2 * r["F_plus"] - 1,
                                  "coherence": r["coherence_plus"],
                                  "phase_plus": r["phase_plus"], "infidelity": r["infidelity"]}
            out.append(row)
            print(f"gamma_m={g:8.0f} tau={tau_ns:5d}ns " + " ".join(
                f"{k}:{v.get('coherence', float('nan')):.4f}" for k, v in row["arms"].items()), flush=True)
    return out


def calibrate(cfg):
    ref = cfg["reference_device"]
    sp = cfg["calibration"]["cpmg_spacing_assumed"]
    n = int(round(ref["T2_CPMG"] / sp))
    comp = cfg["noise"]["components"][0]
    unit = noisemod.make_one_over_f(1.0, 1.0, comp["omega_low"], comp["omega_high"])
    chi_u, _ = filters.dephasing_variance(unit, sequences.cpmg(n, ref["T2_CPMG"], 0.0))
    chi_target = 2 * (1 - ref["T2_CPMG"] / (2 * ref["T1"]))
    A = chi_target / chi_u
    f = noisemod.make_one_over_f(A, 1.0, comp["omega_low"], comp["omega_high"])
    chi_ramsey = {f"{T*1e6:g}us": filters.dephasing_variance(f, sequences.free(T))[0] for T in (0.7e-6, 2e-6, 5e-6)}
    return {"A": A, "chi_target": chi_target, "cpmg_n": n, "chi_ramsey_free": chi_ramsey,
            "config_A": comp["params"]["A"]}


EXPS = {"window": jobs_window, "one_over_f": jobs_one_over_f, "zz": jobs_zz, "mid": jobs_mid}


def main(argv=None):
    git_at_start = git_state()
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", required=True, choices=sorted(list(EXPS) + ["calibrate", "mid_hw"]))
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--max-evals", type=int, default=None)
    ap.add_argument("--out", default="results")
    ap.add_argument("--T", type=float, default=None,
                    help="window length in s for one_over_f/zz/mid/mid_hw (default: config window.T = 0.7 us); "
                         "e.g. 2e-6 for the original 2 us window")
    a = ap.parse_args(argv)
    cfg = load_scenario(CFG_NAME)
    tag = ""
    if a.T is not None:
        if a.exp in ("window", "calibrate"):
            ap.error("--T does not apply to window/calibrate")
        cfg["window"]["T"] = float(a.T)
        tag = f"_T{a.T * 1e6:g}us"
        if a.exp == "mid_hw":
            cfg["sweeps"]["mid_tau_ns"] = cfg["sweeps"].get("mid_tau_ns_long", cfg["sweeps"]["mid_tau_ns"])
    me = a.max_evals or cfg["optimizer"]["max_evals"]
    t0 = time.time()
    if a.exp == "calibrate":
        import json
        print(json.dumps(calibrate(cfg), indent=1))
        return
    if a.exp == "mid_hw":
        payload = {"experiment": "mid_hw", "rows": run_mid_hw(cfg)}
    else:
        jobs = EXPS[a.exp](cfg, me)
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            payload = {"experiment": a.exp, "conditions": list(ex.map(_job, jobs))}
    payload["wall_time_s"] = time.time() - t0
    cfg_rec = {k: v for k, v in cfg.items() if k != "_path"}
    cfg_rec["overrides"] = {"exp": a.exp, "max_evals": me, "T": a.T}
    man = run_manifest(cfg_rec, seeds=cfg["seeds"], command=sys.argv, extra={"git_at_start": git_at_start})
    print("wrote", write_run(a.out, f"willow_{a.exp}{tag}", payload, man), f"({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
