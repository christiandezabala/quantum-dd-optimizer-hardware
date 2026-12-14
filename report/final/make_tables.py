"""Generate the final report's data tables from the pinned result files. Run from the repo root:
    python report/final/make_tables.py
Every number in report/final/generated/*.tex comes from the JSON files listed in report/final/runs_final.json."""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
GEN = ROOT / "report/final/generated"
GEN.mkdir(exist_ok=True)


def latest(prefix):
    runs = sorted(p for p in (ROOT / "results").glob(prefix + "*") if (p / "results.json").exists())
    return runs[-1]


RUNS = {
    "c1": latest("scenario_c_chip1_rp0.0004_gm0_"),
    "c1_rp0": latest("scenario_c_chip1_rp0_gm0_"),
    "c2": latest("scenario_c_chip2_rp0.0023_gm0_"),
    "c2_rp0": latest("scenario_c_chip2_rp0_gm0_"),
    "c2_gm": latest("scenario_c_chip2_rp0.0023_gm40000_"),
}
R = {k: json.loads((v / "results.json").read_text()) for k, v in RUNS.items()}
(ROOT / "report/final/runs_final.json").write_text(json.dumps({k: v.name for k, v in RUNS.items()}, indent=1))


def e(x):
    return f"{1e3 * x:.1f}" if x >= 0.01 else f"{1e3 * x:.2f}"


def best(res, prefix, vz):
    c = {k: v for k, v in res["arms"].items() if k.startswith(prefix) and v["vz"] == vz}
    k = min(c, key=lambda k: c[k]["train"])
    return k.split(" |")[0], float(np.mean(c[k]["eval"]))


def arm(res, name, vz):
    return float(np.mean(res["arms"][f"{name} | {vz} VZ"]["eval"]))


# ---- Table: Scenario C arms
lines = [r"\begin{tabular}{@{}l l cc cc@{}}\toprule",
         r" & & \multicolumn{2}{c}{chip 1, $T=1.4\,\mu$s} & \multicolumn{2}{c}{chip 2, $T=10\,\mu$s}\\",
         r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}",
         r"Arm & where pulses go & static VZ & feedforward VZ & static VZ & feedforward VZ\\\midrule"]
rows = [("Free evolution", "none", lambda r, v: ("", arm(r, "free", v))),
        ("As run (XY4)", r"tone only, as in QM's runs", lambda r, v: ("", arm(r, "as-run XY4", v))),
        ("As run (CPMG-8)", r"tone only", lambda r, v: ("", arm(r, "as-run CPMG-8", v))),
        ("Best uniform", "whole window", lambda r, v: best(r, "uniform-", v)),
        ("Best UDD", "whole window", lambda r, v: best(r, "UDD-", v)),
        ("Best optimized", "whole window", lambda r, v: best(r, "optimized-", v))]
for lab, where, f in rows:
    cells = []
    for key in ("c1", "c2"):
        for vz in ("static", "conditional"):
            name, val = f(R[key], vz)
            n = name.split("-")[-1] if name else ""
            cells.append(f"{e(val)}" + (f"$_{{n={n}}}$" if n else ""))
    lines.append(f"{lab} & {where} & " + " & ".join(cells) + r"\\")
lines.append(r"\midrule")
for key, lab in (("c1", "Floor ($n=0$)"),):
    pass
c1f, c2f = R["c1"]["headroom"]["static"]["floor_n0"], R["c2"]["headroom"]["static"]["floor_n0"]
lines.append(f"Floor ($n=0$) & $T_1$, white dephasing & \\multicolumn{{2}}{{c}}{{{e(c1f)}}} & \\multicolumn{{2}}{{c}}{{{e(c2f)}}}\\\\")
lines.append(r"\bottomrule\end{tabular}")
(GEN / "scenc_arms.tex").write_text("\n".join(lines) + "\n")

# ---- Table: decision
lines = [r"\begin{tabular}{@{}l l c c c c c c@{}}\toprule",
         r"Run & VZ & best canonical & best optimized & $10^3\epsilon_{\rm canon}$ & $10^3\epsilon_{\rm opt}$ & ratio [95\% CI] & wins\\\midrule"]
labels = {"c1": r"chip 1, $r_p=4\times10^{-4}$", "c1_rp0": r"chip 1, $r_p=0$", "c2": r"chip 2, $r_p=2.3\times10^{-3}$",
          "c2_rp0": r"chip 2, $r_p=0$", "c2_gm": r"chip 2, $r_p=2.3\times10^{-3}$, $\Gamma_m=4\times10^4$"}
for key in ("c1", "c1_rp0", "c2", "c2_rp0", "c2_gm"):
    for vz in ("static", "conditional"):
        d = R[key]["decision"][vz]
        lines.append(f"{labels[key] if vz == 'static' else ''} & {'static' if vz == 'static' else 'feedforward'} & "
                     f"{d['best_canonical'].split(' |')[0]} & {d['best_optimized'].split(' |')[0]} & "
                     f"{e(d['eval_mean_canonical'])} & {e(d['eval_mean_optimized'])} & "
                     f"{d['ratio']:.3f} [{d['ci95'][0]:.3f}, {d['ci95'][1]:.3f}] & {100 * d['win_fraction']:.0f}\\%\\\\")
    lines.append(r"\addlinespace")
lines[-1] = r"\bottomrule\end{tabular}"
(GEN / "scenc_decision.tex").write_text("\n".join(lines) + "\n")

# ---- Table: error budget (ablation, static VZ)
terms = ["no readout Stark", "no ZZ", "no A relaxation", "no quasi-static", "no white dephasing", "no T1 of D", "no pulse error"]
names = {"no readout Stark": "Readout Stark shift (ring-up and ring-down)", "no ZZ": "Static ZZ with A",
         "no A relaxation": "A relaxes during the window ($T_1^A$)", "no quasi-static": r"D's quasi-static noise ($T_2^*$)",
         "no white dephasing": r"D's white dephasing ($T_\phi$)", "no T1 of D": r"D's $T_1$", "no pulse error": r"$\pi$-pulse error $r_p$"}
lines = [r"\begin{tabular}{@{}l ccc ccc@{}}\toprule",
         r" & \multicolumn{3}{c}{chip 1} & \multicolumn{3}{c}{chip 2}\\\cmidrule(lr){2-4}\cmidrule(lr){5-7}"]
hdr = []
cols = {}
for key in ("c1", "c2"):
    ab = R[key]["ablation"]["static"]
    ks = list(ab.keys())
    cols[key] = ks
    hdr += [k.split(" |")[0].replace("as-run", "as run") for k in ks]
lines.append("Term switched off & " + " & ".join(hdr) + r"\\\midrule")
lines.append("Total infidelity ($10^3\\epsilon$) & " + " & ".join(e(R[k]["ablation"]["static"][c]["all"]) for k in ("c1", "c2") for c in cols[k]) + r"\\\midrule")
for t in terms:
    cells = []
    for key in ("c1", "c2"):
        for c in cols[key]:
            ab = R[key]["ablation"]["static"][c]
            cells.append(e(max(ab["all"] - ab[t], 0.0)) if ab["all"] - ab[t] > -5e-5 else f"$-${e(ab[t] - ab['all'])}")
    lines.append(f"{names[t]} & " + " & ".join(cells) + r"\\")
lines.append(r"\bottomrule\end{tabular}")
(GEN / "scenc_budget.tex").write_text("\n".join(lines) + "\n")

# ---- numbers for the text
H = json.loads((ROOT / "hardware/results/readout_phase_model.json").read_text())
V = json.loads((ROOT / "hardware/results/validate_scenario_c.json").read_text())
macros = {
    "PMgZeroCtwo": f"{H['chip2']['g0_kHz']:.0f}\\pm{H['chip2']['g0_err_kHz']:.0f}",
    "PMgOneCtwo": f"{H['chip2']['g1_kHz']:.1f}\\pm{H['chip2']['g1_err_kHz']:.1f}",
    "PMgZeroCone": f"{H['chip1']['g0_kHz']:.1f}\\pm{H['chip1']['g0_err_kHz']:.1f}",
    "PMgOneCone": f"{H['chip1']['g1_kHz']:.1f}\\pm{H['chip1']['g1_err_kHz']:.1f}",
    "ValCtwoC": f"{V['chip2_zeta+']['rmse_Crel']:.2f}", "ValCtwoT": f"{V['chip2_zeta+']['rmse_dtheta']:.2f}",
    "ValConeC": f"{V['chip1_zeta+']['rmse_Crel']:.2f}", "ValConeT": f"{V['chip1_zeta+']['rmse_dtheta']:.2f}",
}
for arm_ in ("E", "XY4", "CPMG8"):
    t = H["chip2"]["test"][arm_]
    macros[f"PMCtwo{arm_.replace('8', 'Eight').replace('4', 'Four')}"] = f"{t['rmse_model']:.2f}"
    macros[f"PMCtwoZero{arm_.replace('8', 'Eight').replace('4', 'Four')}"] = f"{t['rmse_zero']:.2f}"
(GEN / "numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in macros.items()))
print(json.dumps({k: v.name for k, v in RUNS.items()}, indent=1))
for k in R:
    for vz in ("static", "conditional"):
        print(k, vz, {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in R[k]["decision"][vz].items()})
        print("   headroom", {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in R[k]["headroom"][vz].items()})
