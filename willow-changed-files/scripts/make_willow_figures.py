"""Figures for the Willow measurement-window study (docs/WILLOW_MEASUREMENT_WINDOW.md).

Reads the most recent checksum-verified results/willow_<exp>_*/ run of each experiment (no new
simulation, except none) and writes figures/fig_willow_*.{png,pdf}. Usage:
  python scripts/make_willow_figures.py
"""
import glob
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

from ddopt.channels import amplitude_damping_infidelity, gamma_from_T1  # noqa: E402
from ddopt.provenance import load_run  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
# categorical slots (validated reference palette, fixed order) + neutral for references
C = {"free": "#8a8a8a", "hahn": "#5c5c5c", "cpmg": "#257de0", "xy4": "#f47230", "xy8": "#00b894",
     "udd": "#f2a600", "optimized": "#ee7fac", "sel": "#257de0"}
LBL = {"free": "free (no DD)", "hahn": "Hahn echo", "cpmg": "CPMG", "xy4": "XY4", "xy8": "XY8",
       "udd": "UDD", "optimized": "CMA-ES optimized"}
T1 = 68e-6
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#9c9c9c", "pdf.fonttype": 42, "lines.linewidth": 1.6,
                     "legend.frameon": False, "savefig.dpi": 200})


WIN = {"T": 0.7e-6, "tag": ""}  # set by main(); "" = Willow 0.7 us window, "_T2us" = original 2 us


def latest(exp, tag=None):
    tag = WIN["tag"] if tag is None else tag
    runs = sorted(glob.glob(str(ROOT / "results" / f"willow_{exp}{tag}_2*")))
    if not runs:
        raise SystemExit(f"no run for {exp}")
    r = load_run(runs[-1])
    return r["payload"], Path(runs[-1]).name


def floor(T):
    return amplitude_damping_infidelity(gamma_from_T1(T, T1))


def save(fig, name, run_ids):
    fig.text(0.995, -0.11, "simulation only - " + ", ".join(run_ids), ha="right", va="bottom",
             fontsize=5, color="#9c9c9c")
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight", metadata={"CreationDate": None}
                    if ext == "pdf" else None)
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------------------
def fig_circuit_sim(T=0.7e-6, tag=""):
    """Pulse diagram of the simulated circuit (Gilad's simplification: readout starts at t=0)."""
    fig, ax = plt.subplots(figsize=(7.0, 2.6))
    ax.set_xlim(-0.52, 0.86)
    ax.set_ylim(-0.4, 3.45)
    ax.axis("off")
    rows = {"A (ancilla)": 2.6, "R_A (readout res.)": 1.6, "D (data)": 0.6}
    for name, y in rows.items():
        ax.plot([-0.22, 0.80], [y, y], color="#9c9c9c", lw=0.8)
        ax.text(-0.52, y, name, va="center", ha="left", fontsize=7.5)
    ax.axvspan(0, 0.7, color="#257de0", alpha=0.06)
    for x, t in ((0, "t = 0\nreadout starts"), (0.7, f"t = T = {T*1e6:g} µs\nscore D")):
        ax.axvline(x, color="#257de0", lw=0.8, ls="--")
        ax.text(x, 3.12, t, ha="center", va="bottom", fontsize=6.5, color="#1757ac")

    def box(x, y, w, txt, fc):
        ax.add_patch(FancyBboxPatch((x, y - 0.22), w, 0.44, boxstyle="round,pad=0.005,rounding_size=0.02",
                                    fc=fc, ec="none"))
        ax.text(x + w / 2, y, txt, ha="center", va="center", fontsize=6.5, color="white")

    box(-0.21, 2.6, 0.1, "reset", "#5c5c5c")
    box(-0.09, 2.6, 0.07, "prep", "#f47230")
    ax.text(-0.12, 2.0, "A prepared in |0> (I),\n|1> (X180) or |+> (Y90)", ha="center", fontsize=5.8)
    box(0.0, 2.6, 0.7, "being measured: ZZ to D (static, jumps if A decays / flips)", "#9dc8f7")
    ax.add_patch(Rectangle((0.0, 1.38), 0.7, 0.44, fc="#84b9f3", ec="none"))
    ax.text(0.35, 1.6, "readout tone for the whole window -> crosstalk photons on D",
            ha="center", va="center", fontsize=6.2)
    box(-0.21, 0.6, 0.1, "reset", "#5c5c5c")
    box(-0.09, 0.6, 0.07, "Y90", "#00b894")
    ax.text(-0.12, 0.05, "D prepared in |+x>\n(dephasing-sensitive)", ha="center", fontsize=5.8)
    import numpy as np
    from ddopt import sequences
    s = sequences.xy8(8, T, 24e-9, guard=4e-9, dt_grid=4e-9)
    for c, ph in zip(s.centers, s.phases):
        x = c / T * 0.7  # drawing coordinates: window always spans [0, 0.7]
        ax.add_patch(Rectangle((x - 0.012, 0.38), 0.024, 0.44, fc="#f47230" if ph == 0 else "#257de0", ec="none"))
        ax.text(x, 0.92, "X" if ph == 0 else "Y", ha="center", fontsize=5.5)
    ax.text(0.35, -0.25, "DD (here XY8, n = 8, 24 ns pulses) runs entirely inside the measurement window",
            ha="center", fontsize=6.3)
    box(0.72, 0.6, 0.07, "tomo", "#5c5c5c")
    save(fig, "fig_willow_circuit_sim" + tag, ["schematic, no data"])


# ---------------------------------------------------------------------------
def by(conds, **kw):
    return [c for c in conds if all(c.get(k) == v for k, v in kw.items())]


def fig_window():
    P, rid = latest("window", "")
    conds = P["conditions"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    fams = ["cpmg", "xy4", "xy8", "udd", "optimized"]
    for ax, T in zip(axes, (2e-6, 0.7e-6)):
        cs = sorted([c for c in conds if math.isclose(c["T"], T)], key=lambda c: c["n"])
        ns = [c["n"] for c in cs]
        width = 0.15
        for j, f in enumerate(fams):
            xs, ys = [], []
            for i, c in enumerate(cs):
                if f in c["test_summary"]:
                    xs.append(i + (j - 2) * (width + 0.02))
                    ys.append(c["test_summary"][f]["infidelity"] * 1e3)
            ax.bar(xs, ys, width=width, color=C[f], label=LBL[f])
        fr = cs[0]["test_summary"]["free"]["infidelity"] * 1e3
        ax.axhline(floor(T) * 1e3, color="#191919", ls="--", lw=1)
        ax.text(len(cs) - 0.55, floor(T) * 1e3, " T1 floor", va="bottom", ha="right", fontsize=6.5)
        ax.set_xticks(range(len(cs)), [f"n = {n}" for n in ns])
        ax.set_title(f"T = {T*1e6:g} µs window  (free evolution: {fr:.1f}e-3)", fontsize=8)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("held-out infidelity 1 - F_avg (x1e-3)")
    axes[0].legend(ncol=5, fontsize=6.5, loc="upper left", bbox_to_anchor=(0, 1.32))
    save(fig, "fig_willow_window", [rid])


def fig_onef():
    P, rid = latest("one_over_f")
    conds = P["conditions"]
    fig, ax = plt.subplots(figsize=(3.6, 2.7))
    scales = sorted({c["onef_scale"] for c in conds})
    series = [("free", 8, "free"), ("hahn", 8, "hahn"), ("cpmg", 8, "cpmg"), ("xy4", 8, "xy4"),
              ("xy8", 8, "xy8"), ("optimized", 8, "optimized")]
    for f, n, key in series:
        ys = [by(conds, onef_scale=s, n=n)[0]["test_summary"][f]["infidelity"] for s in scales]
        ax.plot(scales, ys, marker="o", ms=3.5, color=C[key], label=LBL[f] + ("" if f in ("free", "hahn") else f" (n={n})"),
                ls="--" if f == "optimized" else "-")
    ys16 = [by(conds, onef_scale=s, n=16)[0]["test_summary"]["xy8"]["infidelity"] for s in scales]
    ax.plot(scales, ys16, marker="s", ms=3, color="#008a17", label="XY8 (n=16)")
    ax.axhline(floor(WIN["T"]), color="#191919", ls="--", lw=1)
    ax.text(scales[-1], floor(WIN["T"]) * 0.86, "T1 floor", fontsize=6.5, ha="right")
    ax.axvline(1.0, color="#9c9c9c", lw=0.8, ls=":")
    ax.text(1.05, 0.25, "Willow-calibrated", fontsize=6, color="#5c5c5c", rotation=90, va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("1/f flux-noise amplitude (x Willow-calibrated A)")
    ax.set_ylabel(f"held-out infidelity, T = {WIN['T']*1e6:g} µs")
    ax.legend(fontsize=6, loc="upper left")
    save(fig, "fig_willow_onef" + WIN["tag"], [rid])


def fig_zz():
    P, rid = latest("zz")
    conds = P["conditions"]
    zzs = sorted({c["measurement"]["zz"] for c in conds})
    xk = [z / (2 * math.pi) / 1e3 for z in zzs]
    xpos = range(len(xk))
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True)
    for ax, st, title in zip(axes, ("0", "1", "+"), ("ancilla in |0>", "ancilla in |1>", "ancilla in |+> (random outcome)")):
        for mit, ls in (("off", "-"), ("on", "--")):
            sel = []
            for z in zzs:
                c = [c for c in conds if c["n"] == 8 and c["measurement"]["ancilla_state"] == st and
                     c["measurement"]["zz"] == z and (c["measurement"]["gamma_mit_down"] > 0) == (mit == "on")][0]
                sel.append(c)
            ax.plot(xpos, [c["test_summary"]["free"]["infidelity"] for c in sel], ls=ls, color=C["free"], marker="o", ms=3,
                    label=f"free, MIT {mit}")
            ax.plot(xpos, [c["test_summary"][c["selected_baseline"]]["infidelity"] for c in sel], ls=ls, color=C["xy4"],
                    marker="o", ms=3, label=f"best canonical n=8, MIT {mit}")
            ox = [i for i, c in enumerate(sel) if c["optimization"]]
            if ox:
                ax.plot(ox, [sel[i]["test_summary"]["optimized"]["infidelity"] for i in ox], ls="none", marker="D",
                        ms=4.5, mfc=C["optimized"], mec="white", mew=0.8, label="CMA-ES n=8, MIT on")
        ax.axhline(floor(WIN["T"]), color="#191919", ls=":", lw=1)
        ax.set_yscale("log")
        ax.set_xticks(list(xpos), [f"{x:g}" for x in xk])
        ax.set_xlabel("residual ZZ  xi/2pi (kHz)")
        ax.set_title(title, fontsize=8)
    axes[0].set_ylabel(f"held-out infidelity, T = {WIN['T']*1e6:g} µs")
    h, l = axes[1].get_legend_handles_labels()
    fig.legend(h, l, ncol=5, fontsize=6.2, loc="upper center", bbox_to_anchor=(0.5, 1.08))
    save(fig, "fig_willow_zz" + WIN["tag"], [rid])


def fig_mid():
    P, rid = latest("mid")
    conds = P["conditions"]
    gs = sorted({c["measurement"]["gamma_m"] for c in conds})
    xpos = list(range(len(gs)))
    lab = ["0" if g == 0 else f"{g:.0e}".replace("e+0", "e") for g in gs]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 2.7), gridspec_kw={"width_ratios": [1.35, 1], "wspace": 0.42})
    def row(n):
        return [[c for c in conds if c["n"] == n and c["measurement"]["gamma_m"] == g][0] for g in gs]
    ax.plot(xpos, [c["test_summary"]["free"]["infidelity"] for c in row(4)], color=C["free"], marker="o", ms=3, label="free (no DD)")
    ax.plot(xpos, [c["test_summary"]["hahn"]["infidelity"] for c in row(4)], color=C["hahn"], marker="o", ms=3, label="Hahn echo")
    for n, col in ((4, "#257de0"), (8, "#f47230"), (16, "#00b894")):
        ax.plot(xpos, [c["test_summary"][c["selected_baseline"]]["infidelity"] for c in row(n)], color=col, marker="o",
                ms=3, label=f"best canonical, n={n}")
    for n, col in ((4, "#257de0"), (8, "#f47230")):
        ax.plot(xpos, [c["test_summary"]["optimized"]["infidelity"] for c in row(n)], color=col, ls="none", marker="D",
                ms=4.5, mfc=C["optimized"], mec=col, mew=1.0, label=f"CMA-ES, n={n}")
    ax.axhline(floor(WIN["T"]), color="#191919", ls=":", lw=1)
    ax.set_yscale("log")
    ax.set_xticks(xpos, lab)
    ax.set_xlabel("readout-crosstalk dephasing rate gamma_m (1/s)")
    ax.set_ylabel(f"held-out infidelity, T = {WIN['T']*1e6:g} µs")
    ax.legend(fontsize=6, ncol=2, loc="upper left")
    for k, (n, col) in enumerate(((4, "#257de0"), (8, "#f47230"))):
        cs = row(n)
        r = [c["comparison_opt_vs_selected"]["ratio"] for c in cs]
        lo = [c["comparison_opt_vs_selected"]["ratio_ci"][0] for c in cs]
        hi = [c["comparison_opt_vs_selected"]["ratio_ci"][1] for c in cs]
        xs = [x + (k - 0.5) * 0.18 for x in xpos]
        bx.errorbar(xs, r, yerr=[[a - b for a, b in zip(r, lo)], [b - a for a, b in zip(r, hi)]], fmt="o", ms=3.5,
                    color=col, capsize=2, lw=1, label=f"n = {n}")
    bx.axhline(1, color="#191919", lw=0.8)
    bx.set_xticks(xpos, lab)
    bx.set_xlabel("gamma_m (1/s)")
    bx.set_ylabel("eps_best canonical / eps_CMA-ES\n(>1: optimization helps)")
    bx.legend(fontsize=6.5, loc="upper left")
    save(fig, "fig_willow_mid" + WIN["tag"], [rid])


def fig_mid_hw():
    P, rid = latest("mid_hw")
    rows = P["rows"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 2.7), gridspec_kw={"wspace": 0.38})
    gsel = [0.0, 1e5, 1e6]
    arms = [("ramsey", "Ramsey (free)", "#8a8a8a"), ("echo", "Hahn echo", "#257de0"), ("xy4", "XY4", "#f47230"),
            ("cpmg8", "CPMG-8", "#00b894")]
    for g, ls in zip(gsel, ("-", "--", ":")):
        rr = [r for r in rows if r["gamma_m"] == g]
        for k, name, col in arms:
            pts = [(r["tau"] * 1e9, r["arms"][k]["coherence"]) for r in rr if "coherence" in r["arms"].get(k, {})]
            ax.plot(*zip(*pts), ls=ls, color=col, marker="o", ms=2.5,
                    label=f"{name}" if g == 0 else None)
    for g, ls in zip(gsel, ("-", "--", ":")):
        ax.plot([], [], ls=ls, color="#191919", label=f"gamma_m = {g:g}/s")
    ax.set_xlabel("readout-pulse length = window tau (ns)")
    ax.set_ylabel("D fringe amplitude |<sigma_xy>| (from |+x>)")
    ax.legend(fontsize=5.8, ncol=2, loc="lower left")
    for g, col in zip([1e4, 1e5, 3e5, 1e6], ["#cce3fd", "#84b9f3", "#2370cd", "#0e3d7e"]):
        rr = [r for r in rows if r["gamma_m"] == g]
        import numpy as np
        ph = np.unwrap([0.0] + [r["arms"]["ramsey"]["phase_plus"] for r in rr])[1:]
        bx.plot([r["tau"] * 1e9 for r in rr], ph, color=col, marker="o", ms=2.5,
                label=f"gamma_m = {g:g}/s")
    bx.set_xlabel("readout-pulse length tau (ns)")
    bx.set_ylabel("Ramsey phase of D (rad, unwrapped)\n= integral of ac-Stark shift")
    bx.legend(fontsize=6, loc="upper left")
    save(fig, "fig_willow_mid_hw_prediction" + WIN["tag"], [rid])


def fig_mid_circuit():
    """Proposed hardware experiment: pulse/gate circuit for measurement-induced dephasing."""
    fig, ax = plt.subplots(figsize=(7.0, 2.9))
    ax.set_xlim(-0.8, 1.62)
    ax.set_ylim(-0.75, 3.35)
    ax.axis("off")
    rows = {"A (ancilla)": 2.6, "R_A (readout)": 1.6, "D (data)": 0.6}
    for name, y in rows.items():
        ax.plot([-0.45, 1.6], [y, y], color="#9c9c9c", lw=0.8)
        ax.text(-0.8, y, name, va="center", fontsize=7.5)

    def box(x, y, w, txt, fc, tc="white", h=0.44):
        ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0.005,rounding_size=0.02", fc=fc, ec="none"))
        ax.text(x + w / 2, y, txt, ha="center", va="center", fontsize=6.3, color=tc)

    box(-0.42, 2.6, 0.13, "reset", "#5c5c5c")
    box(-0.42, 0.6, 0.13, "reset", "#5c5c5c")
    box(-0.27, 2.6, 0.22, "X180 or I", "#f47230", h=0.5)
    box(-0.05, 0.6, 0.1, "Y90", "#00b894")
    ax.add_patch(Rectangle((0.08, 1.38), 0.7, 0.44, fc="#84b9f3", ec="none"))
    ax.text(0.43, 1.6, "measure(A): amplitude a, length tau (both swept)", ha="center", va="center", fontsize=6.2)
    for i in range(4):
        x = 0.08 + 0.7 * (i + 0.5) / 4
        ax.add_patch(Rectangle((x - 0.012, 0.38), 0.024, 0.44, fc="#257de0" if i % 2 else "#f47230", ec="none"))
    ax.text(0.43, 0.08, "arm: none (Ramsey) | Y180 at tau/2 (echo) | XY4 | CPMG-n | optimized", ha="center", fontsize=6.2)
    ax.add_patch(Rectangle((0.8, 0.38), 0.25, 0.44, fc="#e6e6e6", ec="none"))
    ax.text(0.925, 0.6, "wait t_dep\n(ring-down)", ha="center", va="center", fontsize=6)
    box(1.07, 0.6, 0.18, "X90(phi)", "#00b894")
    ax.text(1.16, 0.98, "phi swept 0..2pi", ha="center", fontsize=5.8)
    box(1.27, 0.6, 0.31, "measure(D)", "#5c5c5c")
    box(1.27, 2.6, 0.31, "A outcome", "#9c9c9c")
    ax.text(-0.16, 2.12, "A -> |1> or |0>", ha="center", fontsize=5.8)
    ax.text(1.425, 2.12, "(post-select / detect A flips)", ha="center", fontsize=5.8)
    for x, t in ((0.08, "t = 0"), (0.78, "t = tau")):
        ax.axvline(x, color="#257de0", lw=0.8, ls="--")
        ax.text(x, 3.05, t, ha="center", fontsize=6.5, color="#1757ac")
    ax.text(0.4, -0.55, "fit the fringe vs phi:  amplitude -> exp(-Gamma_m tau) x intrinsic decay;  "
            "phase offset -> ac-Stark shift.\nControls: a = 0;  tone detuned by >> kappa;  A in |0> vs |1>;  "
            "interleave all arms.", ha="center", fontsize=6.0)
    save(fig, "fig_willow_mid_experiment_circuit", ["schematic, no data"])


if __name__ == "__main__":
    fig_window()
    fig_mid_circuit()
    for T, tag in ((0.7e-6, ""), (2e-6, "_T2us")):
        WIN.update(T=T, tag=tag)
        if not glob.glob(str(ROOT / "results" / f"willow_mid{tag}_2*")):
            print("skip window", tag, "(no runs)")
            continue
        fig_circuit_sim(T, tag)
        fig_onef()
        fig_zz()
        fig_mid()
        fig_mid_hw()
