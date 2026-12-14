"""Scenario C benchmark: D idle during A's mid-circuit measurement, hardware-informed (QM 14 Dec 2026 data).

Pre-registered protocol (written to protocol.json in the run directory BEFORE any held-out evaluation):
  * Window: A's standard readout tone + QM's ring-down wait, T = tau + t_dep (chip 1: 1.0 + 0.4 us; chip 2: 4.4 + 5.6 us).
    A starts in |+> (p1 = 0.5), the case where the readout effect is a real loss without feedforward.
  * Arms (same T, same pulse width and 4 ns clock for all):
      free | as-run XY4 / CPMG-8 (pulses only during the tone, as in QM's runs) | uniform CPMG-n over the full window
      | UDD-n over the full window | optimized-n (CMA-ES on pulse centres, robust objective over a training ensemble).
    Each with a static virtual Z (one calibrated angle) and with an outcome-conditioned virtual Z (feedforward on A's
    reported outcome, assignment errors included). The VZ is always calibrated on an independent draw.
  * Training ensemble: TRAIN_MODELS perturbed models (seeds 1000+), used for CMA-ES and to pick the best canonical arm.
    Held-out ensemble: EVAL_MODELS perturbed models (seeds 5000+), nominal model included separately.
  * Decision rule (fixed here): optimization has room on a chip if the best optimized arm beats the best canonical arm
    (both picked on the training ensemble, same VZ type) by ratio >= 1.05 in mean held-out infidelity, the paired
    bootstrap 95% CI lower bound of the ratio is > 1, and it wins on >= 90% of held-out models.
  * Headroom (computed before optimizing): best canonical minus the floor at the same pulse count, and minus the
    absolute floor (n = 0).
Run twice: --r-pulse nominal (1 - RB of D, conservative) and --r-pulse 0 (ideal pulses).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import subprocess
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path

import cma
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ddopt.scenario_c import (ChipModel, Draws, draw, evaluate, feasible, floor, load_chip, phases,  # noqa: E402
                              snap, udd_centers, uniform_centers, vz_angles, coherence, infidelity_from)

TRAIN_MODELS, EVAL_MODELS = 12, 48
N_TRAJ_TRAIN, N_TRAJ_EVAL = 800, 2000
N_CANON = (2, 4, 6, 8, 12, 16, 32)
N_OPT = (2, 4, 6, 8)


def perturbed(m: ChipModel, cfg: dict, seed: int) -> ChipModel:
    p = cfg["perturbations"]
    r = np.random.default_rng(seed)
    g = lambda sd: max(0.2, 1 + sd * r.standard_normal())  # noqa: E731
    return replace(m, kappa=r.uniform(*p["kappa"]), g0=m.g0 * g(p["g_rel_sd"]), g1=m.g1 * g(p["g_rel_sd"]),
                   zeta=m.zeta * g(p["zeta_rel_sd"]), T1_A=m.T1_A * g(p["T1_A_rel_sd"]),
                   delta_g=m.delta_g + p["detuning_sd"] * r.standard_normal(),
                   delta_e=m.delta_e + p["detuning_sd"] * r.standard_normal(),
                   tone_offset=r.uniform(*p["tone_offset"]))


def ensemble(m, cfg, seeds, n_traj):
    out = []
    for s in seeds:
        mm = perturbed(m, cfg, s)
        out.append((draw(mm, n_traj, 10 * s + 1), draw(mm, n_traj, 10 * s + 2)))  # (calibration, evaluation)
    return out


def score(centers, ens, conditional):
    return np.array([evaluate(centers, dc, de, conditional) for dc, de in ens])


def centers_from_x(x, n, m: ChipModel):
    """Softmax gap parameterisation: n+1 free gaps that always give a feasible schedule."""
    w = np.exp(x - np.max(x)); w /= w.sum()
    free = m.T - n * m.width - (n + 1) * m.guard
    gaps = m.guard + free * w
    starts = np.cumsum(gaps[:-1]) + np.arange(n) * m.width
    return starts + m.width / 2


def optimize(n, m, ens_train, conditional, seed, budget):
    x0 = np.zeros(n + 1)
    es = cma.CMAEvolutionStrategy(x0, 0.5, {"seed": seed, "maxfevals": budget, "verbose": -9, "popsize": 12})
    best = (math.inf, None)
    while not es.stop():
        xs = es.ask()
        f = []
        for x in xs:
            c = snap(centers_from_x(x, n, m), m)
            v = float(np.mean(score(c, ens_train, conditional))) if feasible(c, m) else 1.0
            f.append(v)
            if v < best[0]:
                best = (v, c)
        es.tell(xs, f)
    return best[1], best[0], es.result.evaluations


def boot_ratio(a, b, rng, B=4000):
    """Paired bootstrap of mean(a)/mean(b) over models."""
    idx = rng.integers(0, len(a), (B, len(a)))
    r = a[idx].mean(1) / b[idx].mean(1)
    return float(np.mean(a) / np.mean(b)), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


def crosscheck(centers, m: ChipModel, n_traj=200, seed=77):
    """Finite-width pi pulses through ddopt.simulator.propagate vs the instantaneous-flip phase model."""
    from ddopt.contracts import PulseSequence
    from ddopt.sequences import ideal_unitary
    from ddopt.simulator import propagate
    d = draw(m, n_traj, seed)
    t_edges = np.arange(len(d.t_mid) + 1) * d.dt
    dedge = np.concatenate([d.delta[:, :1], 0.5 * (d.delta[:, 1:] + d.delta[:, :-1]), d.delta[:, -1:]], axis=1)
    n = len(centers)
    seq = PulseSequence(T=float(t_edges[-1]), centers=tuple(map(float, centers)), widths=(m.width,) * n,
                        phases=tuple([math.pi / 2] * n), angles=(math.pi,) * n, guard=0.0, dt_grid=None,
                        label="check")
    U = propagate(seq, dedge, t_edges, pulse_steps=8)
    M = U @ ideal_unitary(seq).conj().T
    ang = np.angle(M[:, 1, 1]) - np.angle(M[:, 0, 0])
    c_sim = abs(np.mean(np.exp(1j * ang)))
    c_phase = abs(np.mean(np.exp(1j * phases(d, centers))))
    return float(c_sim), float(c_phase)


def ablation(centers, m, conditional, n_traj=2000):
    terms = {"all": {}, "no ZZ": dict(zeta=0.0), "no readout Stark": dict(g0=0.0, g1=0.0),
             "no A relaxation": dict(T1_A=math.inf), "no quasi-static": dict(T2s_D=math.inf),
             "no T1 of D": dict(T1_D=math.inf), "no white dephasing": dict(T_phi=math.inf),
             "no pulse error": dict(r_pulse=0.0)}
    out = {}
    for k, ov in terms.items():
        mm = replace(m, **ov)
        out[k] = evaluate(centers, draw(mm, n_traj, 901), draw(mm, n_traj, 902), conditional)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chip", required=True, choices=["chip1", "chip2"])
    ap.add_argument("--r-pulse", default="nominal")
    ap.add_argument("--budget", type=int, default=600)
    ap.add_argument("--gamma-m", type=float, default=None, help="override Gamma_m (sensitivity run)")
    a = ap.parse_args()
    cfg = json.loads((ROOT / "configs" / f"scenario_c_{a.chip}.json").read_text())
    m = load_chip(a.chip)
    if a.r_pulse != "nominal":
        m = replace(m, r_pulse=float(a.r_pulse))
    if a.gamma_m is not None:
        m = replace(m, gamma_m=a.gamma_m)
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    h = hashlib.sha256(json.dumps(asdict(m), sort_keys=True, default=str).encode()).hexdigest()[:12]
    run = ROOT / "results" / f"scenario_c_{a.chip}_rp{m.r_pulse:g}_gm{m.gamma_m:g}_{stamp}_{h}"
    run.mkdir(parents=True)
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    protocol = dict(model=asdict(m), perturbations=cfg["perturbations"], train_seeds=[1000, 1000 + TRAIN_MODELS],
                    eval_seeds=[5000, 5000 + EVAL_MODELS], n_traj_train=N_TRAJ_TRAIN, n_traj_eval=N_TRAJ_EVAL,
                    n_canonical=N_CANON, n_optimized=N_OPT, cma_budget=a.budget,
                    decision_rule="ratio >= 1.05, paired-bootstrap 95% CI lower bound > 1, wins on >= 90% of held-out models",
                    git=git, command=" ".join(sys.argv), written_utc=stamp)
    (run / "protocol.json").write_text(json.dumps(protocol, indent=1, default=str))
    t0 = time.time()

    canon = {"free": np.array([])}
    canon["as-run XY4"] = uniform_centers(4, m.tau)
    canon["as-run CPMG-8"] = uniform_centers(8, m.tau)
    for n in N_CANON:
        c = snap(uniform_centers(n, m.T), m)
        if feasible(c, m):
            canon[f"uniform-{n}"] = c
        c = snap(udd_centers(n, m.T), m)
        if feasible(c, m):
            canon[f"UDD-{n}"] = c

    tr = ensemble(m, cfg, range(1000, 1000 + TRAIN_MODELS), N_TRAJ_TRAIN)
    ev = ensemble(m, cfg, range(5000, 5000 + EVAL_MODELS), N_TRAJ_EVAL)
    nom = [(draw(m, N_TRAJ_EVAL, 1), draw(m, N_TRAJ_EVAL, 2))]
    res = dict(arms={}, headroom={}, decision={}, crosscheck={}, ablation={})
    for vz in ("static", "conditional"):
        cond = vz == "conditional"
        for name, c in canon.items():
            res["arms"][f"{name} | {vz} VZ"] = dict(kind="canonical", vz=vz, n=len(c), centers_ns=(np.array(c) * 1e9).round(1).tolist(),
                                                     train=float(score(c, tr, cond).mean()), nominal=float(score(c, nom, cond)[0]),
                                                     eval=score(c, ev, cond).tolist())
        cands = {k: v for k, v in res["arms"].items() if v["vz"] == vz and v["kind"] == "canonical"}
        best_c = min(cands, key=lambda k: cands[k]["train"])
        bc = cands[best_c]
        res["headroom"][vz] = dict(best_canonical=best_c, best_canonical_train=bc["train"],
                                   floor_same_n=floor(m, bc["n"]), floor_n0=floor(m, 0),
                                   removable_same_n=bc["train"] - floor(m, bc["n"]),
                                   removable_vs_n0=bc["train"] - floor(m, 0))
        for n in N_OPT:
            c, ftr, nev = optimize(n, m, tr, cond, seed=17 + n, budget=a.budget)
            res["arms"][f"optimized-{n} | {vz} VZ"] = dict(kind="optimized", vz=vz, n=n, centers_ns=(c * 1e9).round(1).tolist(),
                                                           train=ftr, nominal=float(score(c, nom, cond)[0]),
                                                           eval=score(c, ev, cond).tolist(), cma_evals=nev)
            print(f"[{time.time()-t0:6.0f}s] {a.chip} {vz} opt-{n}: train {ftr:.5f}", flush=True)
        opts = {k: v for k, v in res["arms"].items() if v["vz"] == vz and v["kind"] == "optimized"}
        best_o = min(opts, key=lambda k: opts[k]["train"])
        A, B = np.array(bc["eval"]), np.array(opts[best_o]["eval"])
        r, lo, hi = boot_ratio(A, B, np.random.default_rng(3))
        wins = float(np.mean(B < A))
        res["decision"][vz] = dict(best_canonical=best_c, best_optimized=best_o, eval_mean_canonical=float(A.mean()),
                                   eval_mean_optimized=float(B.mean()), ratio=r, ci95=[lo, hi], win_fraction=wins,
                                   room_for_optimization=bool(r >= 1.05 and lo > 1 and wins >= 0.9))
        res["ablation"][vz] = {k: ablation(np.array(res["arms"][k]["centers_ns"]) * 1e-9, m, cond)
                               for k in ("as-run XY4 | %s VZ" % vz, best_c, best_o)}
    for k in ("as-run XY4 | static VZ", res["decision"]["static"]["best_canonical"], res["decision"]["static"]["best_optimized"]):
        res["crosscheck"][k] = crosscheck(np.array(res["arms"][k]["centers_ns"]) * 1e-9, m)
    res["runtime_s"] = time.time() - t0
    (run / "results.json").write_text(json.dumps(res, indent=1))
    sums = "\n".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}" for p in sorted(run.glob("*.json")))
    (run / "SHA256SUMS").write_text(sums + "\n")
    print(run.name)
    for vz in ("static", "conditional"):
        print(vz, json.dumps(res["headroom"][vz]), json.dumps(res["decision"][vz]))
    for k, v in sorted(res["arms"].items(), key=lambda kv: kv[1]["train"]):
        print(f"  {k:32s} n={v['n']:2d} train {v['train']:.5f} nominal {v['nominal']:.5f} eval {np.mean(v['eval']):.5f}")
    print("crosscheck (c_sim, c_phase):", res["crosscheck"])


if __name__ == "__main__":
    main()
