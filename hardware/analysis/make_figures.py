"""Figures for the final report from hardware/results/*.json and results/scenario_c_*/results.json."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from common import ARMS, DEVICES, load_fit, series  # noqa: E402
from readout_phase_model import predicted_dtheta  # noqa: E402

FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
COL = {"R": "#257de0", "E": "#f47230", "XY4": "#00b894", "CPMG8": "#f2a600"}
LAB = {"R": "Ramsey (fit)", "E": "Echo", "XY4": "XY4", "CPMG8": "CPMG-8"}
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "lines.linewidth": 1.6, "pdf.fonttype": 42})


def fig_phase_model():
    pm = json.loads((ROOT / "hardware/results/readout_phase_model.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6))
    for ax, chip, amp, prep in ((axes[0], "chip2", 1.0, "0"), (axes[1], "chip1", 1.0, "1")):
        rows = load_fit(f"{chip}_grid")
        g = {"0": pm[chip]["g0_kHz"] * 2e3 * np.pi, "1": pm[chip]["g1_kHz"] * 2e3 * np.pi}
        tt = np.linspace(0.15e-6, (4.5 if chip == "chip2" else 1.05) * 1e-6, 60)
        for arm in ARMS:
            t, y = series(rows, "dtheta", amp=amp, arm=arm, prep=prep, unwrap=True)
            ax.plot(t * 1e6, y, "o", ms=4.5, color=COL[arm], mec="white", mew=0.6)
            ax.plot(tt * 1e6, [predicted_dtheta(arm, x, amp, g, DEVICES[chip])[prep] for x in tt], "-",
                    color=COL[arm], lw=1.4, label=LAB[arm])
        ax.set_xlabel(r"tone length $\tau$ ($\mu$s)")
        ax.set_ylabel(r"$\Delta\theta$ of D (rad)")
        ax.set_title(f"{'Chip 2' if chip == 'chip2' else 'Chip 1'}, A in |{prep}>, a = a_cal", fontsize=8, color=INK)
    axes[0].legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "fig_phase_model.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def fig_feedforward():
    ps = json.loads((ROOT / "hardware/results/plus_postselect.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.4), sharey=True)
    for ax, chip, tau in ((axes[0], "chip2", 4416), (axes[1], "chip1", 1024)):
        r1 = next(r for r in ps[chip] if r["amp"] == 1.0 and r["tau_ns"] == tau)
        r0 = next(r for r in ps[chip] if r["amp"] == 0.0 and r["tau_ns"] == tau)
        x = np.arange(4)
        un = [r1[a]["C_uncond"] for a in ARMS]
        ff = [r1[a]["C_ffwd"] for a in ARMS]
        base = [r0[a]["C_uncond"] for a in ARMS]
        ax.bar(x - 0.2, un, 0.38, color="#84b9f3", label="no feedforward", edgecolor="white", linewidth=1)
        ax.bar(x + 0.2, ff, 0.38, color="#1b64be", label="outcome-conditioned VZ", edgecolor="white", linewidth=1)
        ax.plot(x, base, "_", ms=18, mew=1.6, color=INK, label="tone off (a = 0)")
        for i in range(4):
            ax.text(x[i] - 0.2, un[i] - 0.07, f"{un[i]:.2f}", ha="center", fontsize=6.5, color=INK)
            ax.text(x[i] + 0.2, ff[i] - 0.07, f"{ff[i]:.2f}", ha="center", fontsize=6.5, color="white")
        ax.set_xticks(x, [LAB[a].replace(" (fit)", "") for a in ARMS])
        ax.set_ylim(0, 1.12)
        ax.set_title(f"{'Chip 2' if chip == 'chip2' else 'Chip 1'}, A in |+>, a = a_cal, tau = {tau} ns", fontsize=8, color=INK)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("D's contrast C")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, fontsize=7)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(FIG / "fig_feedforward.pdf", metadata={"CreationDate": None})
    plt.close(fig)


PIN = {"chip1": "c1", "chip2": "c2"}


def latest(prefix):
    """The pinned run (report/runs_final.json) matching the prefix."""
    pins = json.loads((ROOT / "report/runs_final.json").read_text())
    name = next(v for v in pins.values() if v.startswith(prefix))
    return json.loads((ROOT / "results" / name / "results.json").read_text()), name


def fig_scenario_c():
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for ax, chip in zip(axes, ("chip1", "chip2")):
        rp = "0.0004" if chip == "chip1" else "0.0023"
        res, _ = latest(f"scenario_c_{chip}_rp{rp}_gm0_")
        arms = res["arms"]
        for fam, mk, col in (("uniform", "o", "#257de0"), ("UDD", "s", "#f47230"), ("optimized", "D", "#00b894")):
            for vz, ls, fill in (("static", "-", True), ("conditional", "--", False)):
                pts = sorted((v["n"], np.mean(v["eval"])) for k, v in arms.items()
                             if k.startswith(fam + "-") and v["vz"] == vz)
                if not pts:
                    continue
                n, e = zip(*pts)
                ax.plot(n, e, ls, marker=mk, ms=4, color=col, mfc=col if fill else "white",
                        label=f"{fam} ({vz} VZ)" if chip == "chip1" else None)
        for k, mk in (("as-run XY4", "^"), ("as-run CPMG-8", "v")):
            for vz, fill in (("static", True), ("conditional", False)):
                v = arms[f"{k} | {vz} VZ"]
                ax.plot(v["n"], np.mean(v["eval"]), mk, ms=6, color=INK, mfc=INK if fill else "white",
                        label=f"{k} ({vz} VZ)" if chip == "chip1" else None)
        from ddopt.scenario_c import load_chip, floor  # noqa
        m = load_chip(chip)
        nn = np.arange(0, 33)
        ax.plot(nn, [floor(m, int(k)) for k in nn], ":", color=INK2, lw=1.2, label="floor at n" if chip == "chip1" else None)
        ax.set_xscale("symlog", linthresh=2)
        ax.set_xticks([2, 4, 8, 16, 32], ["2", "4", "8", "16", "32"])
        ax.set_xlabel("number of pi pulses n")
        ax.set_ylabel("D idle infidelity (held-out mean)")
        ax.set_title(f"{'Chip 1: T = 1.4' if chip == 'chip1' else 'Chip 2: T = 10'} us, A in |+>", fontsize=8, color=INK)
    axes[1].set_ylim(0.06, 0.235)
    axes[0].set_ylim(0.005, 0.02)
    fig.legend(loc="lower center", ncol=4, fontsize=6.3, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    fig.savefig(FIG / "fig_scenario_c.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def fig_budget():
    res, _ = latest("scenario_c_chip2_rp0.0023_gm0_")
    ab = res["ablation"]["static"]
    keys = list(ab.keys())
    terms = ["no readout Stark", "no ZZ", "no A relaxation", "no quasi-static", "no white dephasing", "no T1 of D", "no pulse error"]
    fig, ax = plt.subplots(figsize=(7.0, 2.6))
    y = np.arange(len(terms))
    cols = ["#9dc8f7", "#2370cd", "#00b894"]
    for i, k in enumerate(keys):
        full = ab[k]["all"]
        red = [full - ab[k][t] for t in terms]
        ax.barh(y + (i - 1) * 0.27, red, 0.26, color=cols[i], label=f"{k.split(' |')[0]} (total {full:.3f})",
                edgecolor="white", linewidth=0.8)
    ax.set_yticks(y, [t.replace("no ", "") for t in terms])
    ax.invert_yaxis()
    ax.set_xlabel("infidelity removed when the term is switched off (chip 2, static VZ, A in |+>)")
    ax.legend(fontsize=7, loc="lower right")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    fig.savefig(FIG / "fig_budget_chip2.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def fig_schedule():
    res, _ = latest("scenario_c_chip2_rp0.0023_gm0_")
    from ddopt.scenario_c import load_chip, draw  # noqa
    m = load_chip("chip2")
    d = draw(m, 400, 3)
    s1 = d.delta[d.delta[:, 0] > 1e5]  # trajectories with A in |1> at t=0 (ZZ on)
    s0 = d.delta[np.abs(d.delta[:, 0]) < 1e5]
    fig, ax = plt.subplots(figsize=(7.0, 2.3))
    t = d.t_mid * 1e6
    ax.plot(t, s0.mean(0) / 2e3 / np.pi, color="#257de0", label="D's shift, A in |0> (readout Stark)")
    ax.plot(t, s1.mean(0) / 2e3 / np.pi, color="#f47230", label="D's shift, A starts in |1> (ZZ, A may relax)")
    ax.axvspan(0, m.tau * 1e6, color="#f2f2f2", zorder=0)
    ax.text(m.tau * 0.5e6, 262, "A's tone", ha="center", fontsize=7, color=INK2)
    ax.text((m.tau + m.t_dep / 2) * 1e6, 262, "ring-down t_dep (no pulses in QM's runs)", ha="center", fontsize=7, color=INK2)
    rows = [("as-run XY4 | static VZ", -330), (res["decision"]["static"]["best_canonical"], -380),
            (res["decision"]["static"]["best_optimized"], -430)]
    for k, yy in rows:
        c = np.array(res["arms"][k]["centers_ns"]) / 1e3
        ax.plot(c, [yy] * len(c), "|", ms=9, mew=2, color=INK)
        ax.text(10.15, yy, k.split(" |")[0], va="center", fontsize=7, color=INK)
    ax.set_xlim(0, 12.2)
    ax.set_ylim(-470, 300)
    ax.set_xlabel(r"time in the idle window ($\mu$s)")
    ax.set_ylabel("frequency shift (kHz)")
    ax.legend(fontsize=7, loc="center right", bbox_to_anchor=(0.83, 0.42))
    fig.tight_layout()
    fig.savefig(FIG / "fig_schedule_chip2.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))
    which = sys.argv[1:] or ["phase", "ff", "c", "budget", "sched"]
    if "phase" in which: fig_phase_model()
    if "ff" in which: fig_feedforward()
    if "c" in which: fig_scenario_c()
    if "budget" in which: fig_budget()
    if "sched" in which: fig_schedule()


def fig_stack():
    """Where the pipeline sits in the quantum computing stack (schematic, no data)."""
    from matplotlib.patches import FancyBboxPatch
    fig, ax = plt.subplots(figsize=(3.45, 3.3))
    ax.set_xlim(0, 10); ax.set_ylim(0, 10.6); ax.axis("off")
    layers = [
        (9.0, "Application layer (dynamic circuits, error correction)", "#f2f2f2", INK),
        (7.4, "Compiler, which inserts DD into idle periods\n(Qiskit, context-aware DD, GraphDD)", "#f2f2f2", INK),
        (5.25, "This work, which decides whether and how to decouple\nfit and back-test noise model, compute noise floor,\nCMA-ES optimizer (AI), pre-registered test", "#dbe9fb", INK),
        (3.1, "Control system and calibration\n(QM controller, QUA, QUAlibrate)", "#f2f2f2", INK),
        (1.4, "Quantum processor (transmons, or any platform\nwith mid-circuit measurement)", "#f2f2f2", INK),
    ]
    h = {9.0: 1.1, 7.4: 1.25, 5.25: 1.75, 3.1: 1.25, 1.4: 1.25}
    for y, text, fc, tc in layers:
        hh = h[y]
        ax.add_patch(FancyBboxPatch((0.2, y - hh / 2), 9.6, hh, boxstyle="round,pad=0.02,rounding_size=0.15",
                                    fc=fc, ec="#1b64be" if fc != "#f2f2f2" else INK2, lw=1.4 if fc != "#f2f2f2" else 0.8))
        ax.text(5, y, text, ha="center", va="center", fontsize=6.6, color=tc, linespacing=1.25)
    # data flow: calibration data up from the control layer; schedule and frame correction up to the compiler
    for y0, y1, label in ((3.75, 4.35, "calibration data"), (6.15, 6.75, "pulse schedule and frame correction")):
        ax.annotate("", xy=(5, y1), xytext=(5, y0), arrowprops=dict(arrowstyle="-|>", color="#1b64be", lw=1.1))
        ax.text(5.25, (y0 + y1) / 2, label, ha="left", va="center", fontsize=5.8, color=INK2, style="italic")
    fig.tight_layout(pad=0.1)
    fig.savefig(FIG / "fig_stack.pdf", metadata={"CreationDate": None})
    plt.close(fig)


WILLOW_MID_RUN = "willow_mid_20261213T232009Z_926e3a8cfa5d"


def fig_decision_rule():
    """Willow re-target: CMA-ES gain vs measurement-induced dephasing rate, the decision rule and QM's measured bound."""
    import json, math
    P = json.load(open(Path(__file__).resolve().parents[2] / "results" / WILLOW_MID_RUN / "payload.json"))
    conds = P["conditions"]
    gs = sorted({c["measurement"]["gamma_m"] for c in conds})
    lab = ["0" if g == 0 else {1e4: "$10^4$", 3e4: "$3{\\cdot}10^4$", 1e5: "$10^5$", 3e5: "$3{\\cdot}10^5$",
                               1e6: "$10^6$"}[g] for g in gs]
    x = list(range(len(gs)))
    fig, ax = plt.subplots(figsize=(3.45, 2.25))
    ix = {g: i for i, g in enumerate(gs)}
    lo_edge, hi_edge = ix[1e5], ix[3e5]
    ax.axvspan(-0.5, lo_edge, color="#e8e8e8", lw=0)
    ax.axvspan(hi_edge, len(gs) - 0.5, color="#dbe9fb", lw=0)
    ax.text((lo_edge - 0.5) / 2, 1.135, "standard DD\nis enough", ha="center", va="center", fontsize=6.3, color=INK)
    ax.text((hi_edge + len(gs) - 0.5) / 2, 1.135, "test optimized\nDD on hardware", ha="center", va="center",
            fontsize=6.3, color=INK)
    qm = ix[3e4] + math.log(4e4 / 3e4) / math.log(1e5 / 3e4)
    ax.annotate("", xy=(-0.4, 0.875), xytext=(qm, 0.875),
                arrowprops=dict(arrowstyle="-|>", color="#b3261e", lw=1.0))
    ax.plot([qm, qm], [0.86, 0.89], color="#b3261e", lw=1.2)
    ax.text(qm + 0.08, 0.875, "QM measured\n(both chips)", ha="left", va="center", fontsize=6.0, color="#b3261e")
    for k, (n, col) in enumerate(((4, "#257de0"), (8, "#f47230"))):
        cs = [[c for c in conds if c["n"] == n and c["measurement"]["gamma_m"] == g][0] for g in gs]
        r = [c["comparison_opt_vs_selected"]["ratio"] for c in cs]
        lo = [c["comparison_opt_vs_selected"]["ratio_ci"][0] for c in cs]
        hi = [c["comparison_opt_vs_selected"]["ratio_ci"][1] for c in cs]
        xs = [xx + (k - 0.5) * 0.2 for xx in x]
        ax.errorbar(xs, r, yerr=[[a - b for a, b in zip(r, lo)], [b - a for a, b in zip(r, hi)]], fmt="o", ms=3.2,
                    color=col, capsize=1.8, lw=0.9, label=f"{n} pulses")
    ax.axhline(1, color=INK, lw=0.7)
    ax.set_xlim(-0.5, len(gs) - 0.5)
    ax.set_ylim(0.84, 1.2)
    ax.set_xticks(x, lab, fontsize=6.5)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.set_xlabel(r"measurement-induced dephasing rate $\Gamma_m$ (s$^{-1}$)", fontsize=7)
    ax.set_ylabel("gain from optimization\n" + r"($\epsilon_{\rm standard}/\epsilon_{\rm optimized}$)", fontsize=7)
    ax.legend(fontsize=6, loc="upper left", bbox_to_anchor=(0.0, 0.80), frameon=False)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    fig.tight_layout(pad=0.2)
    fig.savefig(FIG / "fig_decision_rule.pdf", metadata={"CreationDate": None})
    fig.savefig(FIG / "fig_decision_rule.png", dpi=200)
    plt.close(fig)
