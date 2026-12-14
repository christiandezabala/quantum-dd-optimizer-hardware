"""Combine repeated 06w runs (same settings, any seeds) and refit with the node's own analysis.

    python combine_runs.py <out dir> <label> <run folder> [<run folder> ...]

Each run folder is a Qualibrate run of 06w_measurement_induced_dephasing (ds_raw.h5 + node.json). Settings are matched
by their (amp, tau, arm, prep) coordinates, single shots are concatenated, P(D=1) is averaged with shot weights, and
calibration_utils.measurement_induced_dephasing.analyse is applied to the merged data with the first run's parameters
and D's confusion matrix from its saved state. Writes <out>/<label>_raw.nc, <label>_fit.nc, <label>_fit.csv and a
W6-style figure <label>_fringes.png (C vs tau per arm and amplitude; Ramsey phase relative to a = 0; Gamma_m).
"""
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))  # measurement_induced_dephasing/ sits next to this file
from measurement_induced_dephasing import CAL_ARMS, MidParameters, analyse  # noqa: E402

out, label, runs = Path(sys.argv[1]), sys.argv[2], [Path(r) for r in sys.argv[3:]]
out.mkdir(parents=True, exist_ok=True)


def key_order(ds):
    keys = list(zip(ds.amp.values.tolist(), ds.tau.values.tolist(), ds.arm.values.tolist(), ds.prep.values.tolist()))
    return keys, np.argsort([str(k) for k in keys])


parts, params, shots = [], None, 0
for r in runs:
    ds = xr.load_dataset(r / "ds_raw.h5")
    nd = json.loads((r / "node.json").read_text(encoding="utf-8"))
    prm = nd.get("parameters") or nd.get("data", {}).get("parameters") or {}
    prm = prm.get("model", prm)
    if params is None:
        params = prm
        state = json.loads((r / "quam_state" / "state.json").read_text(encoding="utf-8"))
    keys, idx = key_order(ds)
    ds = ds.isel(position=idx).assign_coords(position=np.arange(len(idx)))
    parts.append(ds)
n = [ds.sizes.get("shot", 1) for ds in parts]
same = all(key_order(ds)[0] == key_order(parts[0])[0] for ds in parts[1:])
if same:  # repeats of one job: concatenate the shots
    merged = parts[0][[v for v in parts[0].data_vars if "shot" not in parts[0][v].dims]].copy()
    merged["d"] = sum(ds["d"] * k for ds, k in zip(parts, n)) / sum(n)
    if "ia" in merged:
        merged["ia"] = sum(ds["ia"] * k for ds, k in zip(parts, n)) / sum(n)
    for v in ("d_shots", "ia_shots", "qa_shots"):
        if all(v in ds for ds in parts):
            merged[v] = xr.concat([ds[v].drop_vars("shot", errors="ignore") for ds in parts], dim="shot")
    merged["n_shots"] = ("position", np.full(merged.sizes["position"], sum(n)))
else:  # different jobs (e.g. one tau / amplitude group each): union of the settings. A setting in several jobs
    # (the a = 0 reference) has P(D=1) averaged with shot weights; its single shots (only used for post-selection,
    # which needs a > 0) are taken from the first job, cut to the smallest num_shots of the jobs.
    assert len({ds.sizes["phase"] for ds in parts}) == 1, "union mode needs equal num_phases"
    union = {}
    for i, ds in enumerate(parts):
        for pos, k in enumerate(key_order(ds)[0]):
            union.setdefault(k, []).append((i, pos))
    keys = sorted(union, key=str)
    d = np.stack([sum(parts[i]["d"].values[:, pos] * n[i] for i, pos in union[k]) / sum(n[i] for i, _ in union[k])
                  for k in keys], axis=-1)
    m = min(n)
    merged = xr.Dataset(coords={"phase": parts[0].phase.values, "position": np.arange(len(keys))})
    merged["d"] = (("phase", "position"), d)
    for v in ("d_shots", "ia_shots", "qa_shots"):
        if all(v in ds for ds in parts):
            i0 = [union[k][0] for k in keys]
            merged[v] = (("shot", "phase", "position"),
                         np.stack([parts[i][v].values[:m, :, pos] for i, pos in i0], axis=-1))
    merged["n_shots"] = ("position", [sum(n[i] for i, _ in union[k]) for k in keys])
    merged = merged.assign_coords(amp=("position", [k[0] for k in keys]), tau=("position", [k[1] for k in keys]),
                                  arm=("position", [k[2] for k in keys]), prep=("position", [k[3] for k in keys]))
    params = dict(params)
    params["amp_fractions"] = sorted({k[0] for k in keys})
    params["taus_ns"] = sorted({k[1] for k in keys})
    params["arms"] = [a for a in params["arms"] if any(k[2] == a for k in keys)]
    params["ancilla_preps"] = [x for x in ("0", "1", "plus") if any(k[3] == x for k in keys)]
p = MidParameters(**{k: v for k, v in params.items() if k in MidParameters.model_fields})
conf = state["qubits"][p.data_qubit]["resonator"]["confusion_matrix"]
fit = analyse(merged, p, conf)
merged.attrs["runs"] = ";".join(str(r) for r in runs)
fit.attrs["runs"] = merged.attrs["runs"]
lo, hi = int(min(merged.n_shots.values)), int(max(merged.n_shots.values))
fit.attrs["shots_per_setting_phase"] = f"{lo}" if lo == hi else f"{lo}-{hi}"
nsh = {(float(a), int(t), str(r), str(q)): int(k) for a, t, r, q, k in zip(merged.amp.values, merged.tau.values,
       merged.arm.values, merged.prep.values, merged.n_shots.values)}
merged.to_netcdf(out / f"{label}_raw.nc")
fit.to_netcdf(out / f"{label}_fit.nc")

# flat table: one row per (amp, tau, arm, prep)
cols = [v for v in ("C_raw", "C_corr", "C_corr_state", "theta_corr", "C_rel", "dtheta", "P_A1") if v in fit]
with open(out / f"{label}_fit.csv", "w", encoding="utf-8") as f:
    f.write("amp_frac,tau_ns,arm,A_prep," + ",".join(cols) + ",shots\n")
    for a in fit.amp.values:
        for t in fit.tau.values:
            for arm in fit.arm.values:
                for pr in fit.prep.values:
                    vals = [float(fit[c].sel(amp=a, tau=t, arm=arm, prep=pr)) for c in cols]
                    if np.all(np.isnan(vals)):
                        continue
                    f.write(f"{a},{t},{arm},{pr}," + ",".join(f"{v:.5f}" for v in vals) + f",{nsh[(float(a), int(t), str(arm), str(pr))]}\n")

def unwrap_nan(y):
    y = np.array(y, float)
    ok = np.isfinite(y)
    y[ok] = np.unwrap(y[ok])
    return y


import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

arms = [a for a in fit.arm.values if a not in CAL_ARMS]
colors = {"R": "#888888", "E": "#1f77b4", "XY4": "#ff7f0e", "CPMG8": "#2ca02c", "XY8": "#9467bd", "XY16": "#8c564b"}
amps = list(fit.amp.values)
styles = ["-", "--", ":", "-.", (0, (1, 1)), (0, (5, 1))]
preps = list(fit.prep.values)
taus = fit.tau.values
fig, axes = plt.subplots(2, len(preps), figsize=(max(5.4 * len(preps), 8), 8), squeeze=False)
by_amp = len(arms) == 1  # one arm: colour by amplitude instead of by arm
cmap = plt.get_cmap("viridis")


def style(arm, k):
    if by_amp:
        return dict(color=cmap(k / max(len(amps) - 1, 1)), ls="-")
    return dict(color=colors.get(arm, "k"), ls=styles[k % 6])


for j, pr in enumerate(preps):
    ax = axes[0, j]
    for arm in arms:
        for k, a in enumerate(amps):
            y = fit["C_corr"].sel(arm=arm, prep=pr, amp=a).values
            ax.plot(taus, y, marker="o", ms=3.5, **style(arm, k), label=f"{arm}, a={a:g} a_cal")
    ax.set_title(f"D fringe amplitude C, A in |{pr}>")
    ax.set_xlabel("readout length = window tau (ns)")
    ax.set_ylabel("C (readout-corrected, in-situ cal)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=6.5, ncol=2)
    ax = axes[1, j]
    if "dtheta" in fit:
        for arm in arms:
            for k, a in enumerate(amps):
                if a == 0:
                    continue
                y = unwrap_nan(fit["dtheta"].sel(arm=arm, prep=pr, amp=a).values)
                ax.plot(taus, y, marker="o", ms=3.5, **style(arm, k), label=f"{arm}, a={a:g}")
        ax.set_title(f"D phase vs a = 0 (integrated Stark shift), A in |{pr}>")
        ax.set_ylabel("theta(a) - theta(0) (rad)")
        ax.legend(fontsize=6.5, ncol=2)
    ax.set_xlabel("readout length = window tau (ns)")
    ax.axhline(0, color="0.6", lw=0.6)
    ax.grid(alpha=0.3)
fig.suptitle(f"06w {label}: A={p.ancilla_qubit}, D={p.data_qubit}, t_dep {p.t_dep_ns} ns, detuning "
             f"{p.ancilla_readout_detuning_mhz:g} MHz\n{fit.attrs['shots_per_setting_phase']} shots x {p.num_phases} phases per setting", fontsize=10)
fig.tight_layout()
fig.savefig(out / f"{label}_fringes.png", dpi=140)
print("wrote", out / f"{label}_fringes.png")

if len(amps) > 3 and len(arms) > 1:  # many amplitudes: one column per arm, colour = amplitude (W6 layout)
    cm = plt.get_cmap("viridis")
    fig, axes = plt.subplots(len(preps) + 1, len(arms), figsize=(3.9 * len(arms), 3.2 * (len(preps) + 1)),
                             squeeze=False, sharex=True)
    for i, arm in enumerate(arms):
        for j, pr in enumerate(preps):
            ax = axes[j, i]
            for k, a in enumerate(amps):
                ax.plot(taus, fit["C_corr"].sel(arm=arm, prep=pr, amp=a).values, "o-", ms=3,
                        color=cm(k / (len(amps) - 1)), label=f"a={a:g}")
            ax.set_title(f"{arm}, A in |{pr}>", fontsize=10)
            ax.set_ylim(0.85, 1.15)
            ax.grid(alpha=0.3)
            if i == 0:
                ax.set_ylabel("C (in-situ readout-corrected)")
        ax = axes[-1, i]
        for j, pr in enumerate(preps):
            for k, a in enumerate(amps):
                if a == 0:
                    continue
                ax.plot(taus, unwrap_nan(fit["dtheta"].sel(arm=arm, prep=pr, amp=a).values), "o-" if j == 0 else "s--",
                        ms=3, color=cm(k / (len(amps) - 1)))
        ax.set_title(f"{arm}: D phase vs a = 0 (o-: A|{preps[0]}>, s--: A|{preps[-1]}>)", fontsize=9)
        ax.axhline(0, color="0.5", lw=0.6)
        ax.grid(alpha=0.3)
        ax.set_xlabel("window tau (ns)")
        if i == 0:
            ax.set_ylabel("theta(a) - theta(0) (rad)")
    axes[0, -1].legend(fontsize=7, title="a / a_cal", title_fontsize=7, ncol=2)
    fig.suptitle(f"06w {label}: A={p.ancilla_qubit}, D={p.data_qubit}, t_dep {p.t_dep_ns} ns, detuning "
                 f"{p.ancilla_readout_detuning_mhz:g} MHz, {fit.attrs['shots_per_setting_phase']} shots x "
                 f"{p.num_phases} phases per setting", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / f"{label}_by_arm.png", dpi=140)
    print("wrote", out / f"{label}_by_arm.png")

# Gamma_m from C_rel = exp(-Gamma_m tau) and the Stark rate from dtheta / tau, per arm / prep / amp
if "C_rel" in fit:
    print("Gamma_m (1/s) = -ln(C_rel) / tau; Stark/2pi (kHz) = dtheta / (2 pi tau)")
    for a in amps:
        if a == 0:
            continue
        for pr in preps:
            for arm in arms:
                cr = fit["C_rel"].sel(amp=a, prep=pr, arm=arm).values
                dt = fit["dtheta"].sel(amp=a, prep=pr, arm=arm).values
                g = -np.log(cr) / (taus * 1e-9)
                st = dt / (2 * np.pi * taus * 1e-9) / 1e3
                print(f"  a={a:g} A|{pr}> {arm:5s} " + "  ".join(
                    f"tau {t}: C_rel {c:.3f} G {gg:9.3g} Stark {s:+7.1f} kHz" for t, c, gg, s in zip(taus, cr, g, st)))
