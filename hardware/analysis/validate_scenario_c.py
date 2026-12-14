"""Step 2a: test the Scenario C noise model against the A|+> runs, which were NOT used to build it.

For each plus-run setting (as run: D pulses only inside the tone, nothing during t_dep) the model predicts
  - C_rel = C(a_cal)/C(0) with A in |+> and no feedforward (|E exp(i phi)| ratio), and
  - dtheta = theta(A reported 0) - theta(A reported 1), the branch-differential phase.
Measured values come from hardware/results/plus_postselect.json. dtheta is compared only where A's outcome is
informative (two-Gaussian separation >= 3, i.e. chip 1 at a_cal, chip 2 at tau = 4416 ns).
The sign of zeta relative to the fitted Stark coefficients is not fixed by QM's conventions (chip 1: magnitude only;
both chips: the fringe-phase sign convention of g vs the frequency convention of zeta). Both signs are scored on the
label-free C_rel and the better one is used downstream (one binary choice per chip, stated in the report).
"""
import json, sys
from dataclasses import replace
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from ddopt.scenario_c import load_chip, draw, phases, uniform_centers  # noqa

OUT = Path(__file__).resolve().parents[1] / "results"
meas = json.loads((OUT / "plus_postselect.json").read_text())
NP = {"R": 0, "E": 1, "XY4": 4, "CPMG8": 8}


def predict(m, tau, arm, amp, seed=11, n=4000):
    mm = replace(m, tau=tau, amp=amp, p1=0.5)
    d = draw(mm, n, seed)
    phi = phases(d, uniform_centers(NP[arm], tau))
    C = abs(np.mean(np.exp(1j * phi)))
    th = [np.angle(np.mean(np.exp(1j * phi[d.reported == k]))) for k in (0, 1)]
    # an odd number of pi pulses mirrors the fringe phase that D's analysis pulse reads out
    return C, float((-1) ** NP[arm] * np.angle(np.exp(1j * (th[0] - th[1]))))


out = {}
for chip, signs in (("chip1", (+1, -1)), ("chip2", (+1, -1))):
    base = load_chip(chip)
    for sgn in signs:
        m = replace(base, zeta=abs(base.zeta) * sgn)
        rows = []
        for r1 in meas[chip]:
            if r1["amp"] != 1.0:
                continue
            r0 = next(r for r in meas[chip] if r["amp"] == 0.0 and r["tau_ns"] == r1["tau_ns"])
            for arm in ("R", "E", "XY4", "CPMG8"):
                tau = r1["tau_ns"] * 1e-9
                C1, dth = predict(m, tau, arm, 1.0)
                C0, _ = predict(m, tau, arm, 0.0)
                rows.append(dict(tau_ns=r1["tau_ns"], arm=arm, sep=r1["mixture_separation"],
                                 Crel_meas=r1[arm]["C_uncond"] / r0[arm]["C_uncond"], Crel_model=C1 / C0,
                                 dth_meas=r1[arm]["dtheta"], dth_model=dth))
        e_c = np.array([r["Crel_meas"] - r["Crel_model"] for r in rows])
        inf = [r for r in rows if r["sep"] >= 3]
        # A's outcome labels (which IQ blob is |0>) are not recorded in the plus runs, so compare |dtheta|
        e_t = np.array([abs(r["dth_meas"]) - abs(r["dth_model"]) for r in inf])
        key = f"{chip}_zeta{'+' if sgn > 0 else '-'}"
        out[key] = dict(rows=rows, rmse_Crel=float(np.sqrt(np.mean(e_c ** 2))),
                        rmse_dtheta=float(np.sqrt(np.mean(e_t ** 2))) if len(e_t) else None)
        print(f"{key}: RMSE C_rel {out[key]['rmse_Crel']:.3f}, RMSE dtheta {out[key]['rmse_dtheta']:.3f} rad")
        for r in rows:
            print(f"   tau {r['tau_ns']:5d} {r['arm']:5s} C_rel meas {r['Crel_meas']:.2f} model {r['Crel_model']:.2f} | "
                  f"dtheta meas {r['dth_meas']:+.2f} model {r['dth_model']:+.2f} (sep {r['sep']:.1f})")
(OUT / "validate_scenario_c.json").write_text(json.dumps(out, indent=1))
