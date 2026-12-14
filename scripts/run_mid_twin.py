"""Simulated runs of QM's node 06w, analysed with QM's own analyse(), in two parts.

1. VALIDATION: re-run the settings QM measured (grid at a = 0 and a_cal, A in |0>/|1>; A in |+>) and compare C_rel and
   dtheta (and, for |+>, contrast with and without feedforward) with QM's data.
2. PREDICTION: the proposed job for QM: the same node and analysis, the as-run arms plus whole-window arms
   (suffix w: pi pulses spread over [0, tau + t_dep]) and an optimized schedule from Scenario C. Several seeds give the
   shot-noise spread QM should expect at their shot counts.
Writes results/mid_twin_<stamp>/{protocol.json, validation.json, prediction.json, prediction_<chip>.csv, SHA256SUMS}.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ddopt import mid_twin as T  # noqa: E402
from ddopt.scenario_c import load_chip  # noqa: E402

SHOTS = {"chip1": 800, "chip2": 2000}               # QM's shots per (setting, phase)
GRID_TAUS = {"chip1": [192, 320, 512, 704, 1024], "chip2": [192, 320, 512, 704, 1024, 1536, 2048, 3072, 4416]}
PLUS_TAUS = {"chip1": [512, 1024], "chip2": [704, 2048, 4416]}
PRED_TAUS = {"chip1": [512, 1024], "chip2": [2048, 4416]}
AS_RUN = ["R", "E", "XY4", "CPMG8"]


def register_optimized():
    """Optimized schedules from the pinned Scenario C runs, at A's standard readout length (chip 1: 1 us, chip 2: 4.4 us).
    For other tau the centres are scaled with the window (labelled as such). Centres rounded to whole ns (QM's grid)."""
    runs = json.loads((ROOT / "report/final/runs_final.json").read_text()) if (ROOT / "report/final/runs_final.json").exists() \
        else json.loads((ROOT / "report/runs_final.json").read_text())
    out = {}
    for chip, key, arm, axes in (("chip2", "c2", "optimized-8 | static VZ", T.XY_AXES[8]),
                                 ("chip1", "c1", "optimized-2 | static VZ", ["Y", "Y"])):
        res = json.loads((ROOT / "results" / runs[key] / "results.json").read_text())
        cen = np.array(res["arms"][arm]["centers_ns"])
        m = load_chip(chip)
        T0 = (m.tau + m.t_dep) * 1e9
        name = f"OPT{len(cen)}w_{chip}"
        T.register_arm(name, axes, centres_ns=lambda tau, tdep, c=cen, T0=T0: list(np.round(c * (tau + tdep) / T0)))
        out[chip] = dict(name=name, source_run=runs[key], arm=arm, centres_ns_at_standard_tau=cen.tolist())
    T.register_arm("CPMG2w", ["Y", "Y"])
    return out


def measured(chip, name):
    sys.path.insert(0, str(ROOT / "hardware/analysis"))
    from common import load_fit
    return load_fit(f"{chip}_{name}")


def validate(chip, seed):
    rows = []
    ds, out = T.run_node(chip, [0.0, 1.0], GRID_TAUS[chip], AS_RUN, ["0", "1"], SHOTS[chip], seed=seed)
    meas = [r for r in measured(chip, "grid") if r["amp"] == 1.0 and r["arm"] in AS_RUN]
    for r in meas:
        tau_ns = int(round(r["tau"] * 1e9))
        sel = dict(amp=1.0, tau=tau_ns, arm=r["arm"], prep=r["prep"])
        try:
            cr, dth = float(out["C_rel"].sel(**sel)), float(out["dtheta"].sel(**sel))
        except KeyError:
            continue
        if not np.isfinite(cr):
            continue
        rows.append(dict(kind="grid", tau_ns=tau_ns, arm=r["arm"], prep=r["prep"], Crel_meas=r["C_rel"], Crel_twin=cr,
                         dth_meas=r["dtheta"], dth_twin=dth))
    plus_meas = json.loads((ROOT / "hardware/results/plus_postselect.json").read_text())[chip]
    ds, out = T.run_node(chip, [0.0, 1.0], PLUS_TAUS[chip], AS_RUN, ["0", "1", "plus"], SHOTS[chip], seed=seed + 1)
    for r in plus_meas:
        if r["amp"] != 1.0:
            continue
        for arm in AS_RUN:
            sel = dict(amp=1.0, tau=r["tau_ns"], arm=arm, prep="plus")
            c1 = float(out["C_corr"].sel(**sel)); c0 = float(out["C_corr"].sel(**{**sel, "amp": 0.0}))
            m0 = next(x for x in plus_meas if x["amp"] == 0.0 and x["tau_ns"] == r["tau_ns"])[arm]["C_uncond"]
            rows.append(dict(kind="plus", tau_ns=r["tau_ns"], arm=arm, prep="plus",
                             Crel_meas=r[arm]["C_uncond"] / m0, Crel_twin=c1 / c0,
                             ffwd_meas=r[arm]["C_ffwd"] / m0, ffwd_twin=T.feedforward_contrast(out, 1.0, r["tau_ns"], arm) / c0,
                             sep_meas=r["mixture_separation"]))
    return rows


def predict(chip, arms, seeds):
    recs = {}
    for s in seeds:
        ds, out = T.run_node(chip, [0.0, 1.0], PRED_TAUS[chip], arms, ["0", "1", "plus"], SHOTS[chip], seed=100 + s)
        for tau in PRED_TAUS[chip]:
            for arm in arms:
                for prep in ("0", "1", "plus"):
                    sel = dict(amp=1.0, tau=tau, arm=arm, prep=prep)
                    try:
                        v = dict(C_corr=float(out["C_corr"].sel(**sel)), C_corr_a0=float(out["C_corr"].sel(**{**sel, "amp": 0.0})),
                                 C_rel=float(out["C_rel"].sel(**sel)), dtheta=float(out["dtheta"].sel(**sel)))
                    except KeyError:
                        continue
                    if not np.isfinite(v["C_corr"]):
                        continue
                    if prep == "plus":
                        v["C_ffwd"] = T.feedforward_contrast(out, 1.0, tau, arm)
                    recs.setdefault((tau, arm, prep), []).append(v)
    table = []
    for (tau, arm, prep), vs in sorted(recs.items()):
        row = dict(chip=chip, tau_ns=tau, arm=arm, A_prep=prep, n_seeds=len(vs))
        for k in vs[0]:
            x = np.array([v[k] for v in vs])
            row[k] = float(x.mean()); row[k + "_sd"] = float(x.std(ddof=1)) if len(x) > 1 else float("nan")
        table.append(row)
    return table


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--chips", nargs="+", default=["chip1", "chip2"])
    a = ap.parse_args()
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run = ROOT / "results" / f"mid_twin_{stamp}"
    run.mkdir(parents=True)
    opt = register_optimized()
    arms = {"chip1": ["R", "XY4", "CPMG8", "CPMG2w", "XY4w", "XY8w", opt["chip1"]["name"]],
            "chip2": ["R", "XY4", "CPMG8", "XY4w", "XY8w", "CPMG8w", opt["chip2"]["name"]]}
    proto = dict(node="QM 06w_measurement_induced_dephasing (hardware/qm_code), emulated by ddopt.mid_twin",
                 analysis="QM analyse() from hardware/qm_code/measurement_induced_dephasing.py, unmodified",
                 shots=SHOTS, num_phases=8, validation=dict(grid_taus=GRID_TAUS, plus_taus=PLUS_TAUS, seeds=[0, 1]),
                 prediction=dict(taus=PRED_TAUS, arms=arms, preps=["0", "1", "plus"], amps=[0.0, 1.0],
                                 seeds=list(range(100, 100 + a.seeds))), optimized=opt,
                 models={c: json.loads((ROOT / "configs" / f"scenario_c_{c}.json").read_text())["model"] for c in a.chips},
                 command=" ".join(sys.argv), written_utc=stamp)
    (run / "protocol.json").write_text(json.dumps(proto, indent=1))
    t0 = time.time()
    val, pred = {}, {}
    for chip in a.chips:
        val[chip] = validate(chip, seed=0)
        print(f"[{time.time()-t0:5.0f}s] {chip} validation done", flush=True)
        pred[chip] = predict(chip, arms[chip], range(a.seeds))
        print(f"[{time.time()-t0:5.0f}s] {chip} prediction done", flush=True)
        with open(run / f"prediction_{chip}.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pred[chip][0].keys()) + (["C_ffwd", "C_ffwd_sd"] if "C_ffwd" not in pred[chip][0] else []))
            w.writeheader()
            for r in pred[chip]:
                w.writerow(r)
    (run / "validation.json").write_text(json.dumps(val, indent=1))
    (run / "prediction.json").write_text(json.dumps(pred, indent=1))
    sums = "\n".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}" for p in sorted(run.iterdir()) if p.is_file())
    (run / "SHA256SUMS").write_text(sums + "\n")
    for chip in a.chips:
        g = [r for r in val[chip] if r["kind"] == "grid"]
        e_c = np.array([r["Crel_twin"] - r["Crel_meas"] for r in g]); e_t = np.array([np.angle(np.exp(1j * (r["dth_twin"] - r["dth_meas"]))) for r in g])
        print(chip, f"grid a_cal: RMSE C_rel {np.sqrt(np.mean(e_c**2)):.3f}, RMSE dtheta {np.sqrt(np.mean(e_t**2)):.3f} rad (n={len(g)})")
        for r in val[chip]:
            if r["kind"] == "plus":
                print(f"   plus tau {r['tau_ns']} {r['arm']:5s} C_rel meas {r['Crel_meas']:.2f} twin {r['Crel_twin']:.2f} | ffwd meas {r['ffwd_meas']:.2f} twin {r['ffwd_twin']:.2f}")
        for r in pred[chip]:
            if r["A_prep"] == "plus":
                print(f"   PRED tau {r['tau_ns']} {r['arm']:12s} C_rel {r['C_rel']:.2f}+-{r['C_rel_sd']:.2f}  C_ffwd/C(0) {r['C_ffwd']/r['C_corr_a0']:.2f}")
    print(run.name, f"{time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
