<div align="center">

# Quantum DD Optimizer

### Measurement-aware dynamical decoupling for a spectator qubit during mid-circuit readout
#### Final report (15 Dec 2026): simulation, hardware data from Quantum Machines, and a protocol-exact emulation

**Christian De Zabala F. · Madeline Feldner · Zarar Haider · Udaya Vijay Anand**<br>
Columbia University · COMS 4995W Lab-to-Market: Quantum & AI

[Paper source (single file, IEEE conference)](report/merged.tex) ·
[QM's hardware data and report](hardware/) ·
[Proposal sent to QM](docs/MID_EXPERIMENT_PROTOCOL.md) ·
[Progress log](docs/PROGRESS.md)

</div>

> [!IMPORTANT]
> **Hardware data come from Quantum Machines (Gilad Sivan, 14 Dec 2026), not from us.** QM ran our
> measurement-induced-dephasing protocol on two fixed-frequency transmon pairs. Every other result in this
> repository is simulation. No optimized or whole-window DD schedule from this repository has run on hardware.

---

## Overview

A qubit D idles while its neighbour A is measured mid-circuit. We asked whether optimizing the timing and phases
of a dynamical-decoupling (DD) sequence beats standard sequences for D, under a fair, pre-registered, held-out
comparison. The study has four stages: generic simulation (Scenarios A and B), a device re-target, QM's hardware
runs, and our analysis of those runs (a validated noise model, the hardware-informed Scenario C, and a shot-level
emulation of QM's node analysed with QM's own code).

## Key results

| Question | Answer |
|---|---|
| Does optimized DD beat the best standard sequence once a virtual-Z frame correction is allowed? | **No**, in every setting tested: generic noise (≤1 %), a fixed readout shift (≤5 %, reverses under ±100 ns timing errors), and the hardware-informed Scenario C (fails the pre-registered rule on both chips). |
| What did QM's hardware show? | Measurement-induced dephasing is **unresolved** at the calibrated readout amplitude (Γm ≲ 4×10⁴ s⁻¹). The readout leaves a large **coherent, A-state-dependent phase** on D (ac-Stark ring-up/ring-down plus static ZZ). |
| Does our model of that phase hold up? | Fitted on the Ramsey arm only, it predicts the held-out echo/XY4/CPMG-8 phases (chip 2: 0.10–0.14 rad RMS vs 0.28–0.47 rad for "no phase") and the A-in-\|+⟩ runs it never saw. |
| What is the largest removable error? | The **ring-down wait after the tone**, where QM's protocol (like most) applies no pulses. Standard DD over the whole window cuts D's infidelity about 2.3× in simulation, more than feeding forward A's outcome. |
| Willow-like re-target (0.7 µs window, Dec 2026)? | XY4/XY8 sit on the T₁ floor (3.5×10⁻³ vs 3.42×10⁻³) for 1/f and static ZZ; CMA-ES helps at equal n only under strong readout-crosstalk photon noise (Γm = 10⁶ s⁻¹: ratio 1.10 at n = 4; exploratory). This set the decision rule QM's run was judged by. |
| What should QM run next? | One change to their node: whole-window arms (`XY4w`, `XY8w`, `CPMG8w`) in [`hardware/qm_code/proposed/`](hardware/qm_code/proposed/), with predicted outcomes from the emulation. |

All numbers trace to runs pinned in [`report/runs.json`](report/runs.json) (Scenarios A/B) and
[`report/runs_final.json`](report/runs_final.json) (hardware analysis, Scenario C, emulation).

## Repository layout

| Path | What it holds |
|---|---|
| `report/merged.tex`, `report/refs.bib` | The final report: one IEEE-conference LaTeX file (paper + supplement) and its bibliography |
| `report/generated/` | Tables and number macros embedded verbatim in `merged.tex` (never hand-edited) |
| `figures/` | Every figure the report uses (`qm_*` are QM's, the rest are ours) |
| `src/ddopt/` | Simulator library; `measurement.py` (Willow re-target), `scenario_c.py` (D during A's readout, hardware-informed) and `mid_twin.py` (emulation of QM's node) |
| `configs/` | Scenario configurations; `willow_measurement.json` (Willow re-target); `scenario_c_chip{1,2}.json` carry QM's device numbers with sources |
| `scripts/` | `run_*.py` experiments, `make_report_artifacts.py` (midterm tables), `make_final_artifacts.py` (final tables/figures), `manuscript.py` (checks) |
| `results/<run_id>/` | Immutable run outputs with checksums |
| `hardware/` | QM's data (`data/`, `raw/`), report and figures, QM's code (`qm_code/`, plus the proposed change in `qm_code/proposed/`), our analysis (`analysis/`, `results/`) |
| `docs/` | Conventions, plans, progress log, the protocol sent to QM; midterm review documents in `docs/archive/` |
| `qua/` | Our SDK-free QUA schedule translator (not hardware tested) |
| `tests/` | Unit and integration tests |

## Willow re-target (13 Dec 2026)

On feedback from QM (Gilad Sivan), the model was re-targeted to Willow-referenced parameters (T₁ = 68 µs,
T₂,CPMG = 89 µs), a 0.7 µs window inside an ancilla readout, and dedicated 1/f, ZZ and measurement-induced-dephasing
sweeps; its prediction table is what QM's hardware run tested. Study and figures:
[`docs/WILLOW_MEASUREMENT_WINDOW.md`](docs/WILLOW_MEASUREMENT_WINDOW.md); meeting notes:
[`docs/MEETING_PREP_GILAD.md`](docs/MEETING_PREP_GILAD.md); code: `src/ddopt/measurement.py`, `scripts/run_willow.py`,
`scripts/make_willow_figures.py`, `configs/willow_measurement.json`.

```bash
for e in window one_over_f zz mid mid_hw; do python scripts/run_willow.py --exp $e; done
python scripts/make_willow_figures.py
```

## Contents

- [Paper and website](#paper-and-website)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Reproducing the study](#reproducing-the-study)
- [Architecture](#architecture)
- [Physics conventions](#physics-conventions)
- [Scientific integrity](#scientific-integrity)
- [Hardware status](#hardware-status)
- [FAQ](#faq)
- [Roadmap](#roadmap)
- [Team](#team)
- [Citing](#citing)
- [Contributing, releases, security](#contributing-releases-security)
- [License](#license)
- [Editing the paper (GitHub and Overleaf)](#editing-the-paper-github-and-overleaf)

## Paper and website

| | |
|---|---|
| **Online paper** | https://udsy19.github.io/quantum-dd-optimizer/ |
| **Source** | [`report/merged.tex`](report/merged.tex): the single canonical manuscript (IEEE paper, ≤ 6 pages, plus an S-numbered supplement) |
| **PDFs** | Not tracked in git. CI artifacts (**Actions → run → Artifacts → report-pdf**), the PDF links on the website, and [Release](https://github.com/udsy19/quantum-dd-optimizer/releases) assets: `combined_report.pdf` (submission PDF, paper + supplement), `main.pdf`, `appendix.pdf` |
| **Build** | `PYTHON=python bash scripts/build_report.sh` (needs `latexmk`, `texlive-publishers`, `poppler-utils`) |

The website is generated from the same sources: the paper text is rendered from `report/` at
build time, numbers come from the pinned runs, and the figures are interactive. Every push to
`main` rebuilds and redeploys it via [`.github/workflows/pages.yml`](.github/workflows/pages.yml),
so editing `report/` updates the site automatically.

## Installation

Requires Python ≥ 3.11 (tested on 3.11 and 3.13).

```bash
git clone https://github.com/udsy19/quantum-dd-optimizer.git
cd quantum-dd-optimizer
python -m venv .venv && source .venv/bin/activate
pip install -e ".[test]"
python -m pytest -q
```

Exact versions used for the recorded runs are in [`requirements-lock.txt`](requirements-lock.txt).
Optional tools: `latexmk` + TeX Live (`texlive-publishers`) and `poppler-utils` for the paper,
and `pandoc` for the website.

## Quick start

```python
from ddopt import sequences, simulator
from ddopt.scenarios import load_scenario, scenario_noise, sim_config

cfg = load_scenario("scenario_a")                 # synthetic assumptions, see configs/
noise = scenario_noise(cfg)
seq = sequences.xy8(8, T=2e-6, width=32e-9, guard=4e-9, dt_grid=4e-9)
res = simulator.simulate(seq, noise, sim_config(cfg, seed=1, n_traj=512))
print(f"{res.infidelity:.3e} ± {res.infidelity_stderr:.1e}")
```

Analytic filter-function prediction for the same noise model:

```python
from ddopt import filters
chi, err = filters.dephasing_variance(noise, seq)   # χ = (1/2π) ∫ S₂(ω) |Y(ω)|² dω
```

## Reproducing the study

Each experiment script writes a new immutable `results/<run_id>/` (payload, manifest with git
state / package versions / seeds / command, `SHA256SUMS`) and refuses to overwrite.

```bash
python scripts/run_g3_validation.py --n-traj 64000                 # Monte Carlo vs filter function
python scripts/run_spectroscopy.py                                 # synthetic spectroscopy, held-out scoring
python scripts/run_benchmark.py --scenario scenario_a              # pre-registered benchmark
python scripts/run_benchmark.py --scenario scenario_b --robustness # Stark shift + robustness sweep
python scripts/run_benchmark.py --scenario scenario_a --T 4e-6 --name benchmark_scenario_a_T4us
python scripts/run_model_based.py --spectroscopy-run <spectroscopy run id>
python scripts/run_convergence.py --scenario scenario_a --n 8      # exploratory diagnostic
python scripts/run_tests_recorded.py                               # stores the test-suite outcome

python -m ddopt.provenance verify results/<run_id>                 # verify checksums
python scripts/make_report_artifacts.py                            # figures, tables, number macros, ledger
python scripts/manuscript.py sync-generated --write                # copy generated blocks into report/merged.tex
python scripts/make_evidence_map.py                                # refresh the claim ledger
bash scripts/build_report.sh                                       # paper PDFs (runs manuscript.py check)
python scripts/build_site.py                                       # website → site/dist/
```

Approximate wall time on 4 CPU cores: Scenario A ≈ 5 min; Scenario B with robustness ≈ 20 min;
G3 validation ≈ 7 min; spectroscopy ≈ 2–6 min.

## Architecture

```mermaid
flowchart LR
  subgraph lib["src/ddopt"]
    N[noise<br/>PSDs & samplers] --> F[filters<br/>filter functions]
    N --> S[simulator<br/>finite-pulse MC]
    Q[sequences<br/>CPMG/XY4/XY8/UDD] --> S
    C[channels<br/>PTMs, T1] --> S
    S --> O[optimizer<br/>CMA-ES]
    S --> E[evaluation<br/>baselines, bootstrap]
    F --> SP[spectroscopy<br/>fits, held-out]
  end
  cfg[configs/] --> X[scripts/run_*]
  lib --> X
  X --> R[(results/&lt;run_id&gt;<br/>payload + manifest + SHA256)]
  R --> A[make_report_artifacts.py] --> G[report/generated<br/>tables, macros, figures]
  G --> M[report/merged.tex<br/>generated blocks] --> P[PDFs]
  G --> W[build_site.py → website]
  P --> W
```

| Module | Purpose |
|---|---|
| `noise` | Two-sided PSD models (1/f, Lorentzian/OU, white, telegraph) and exact samplers |
| `filters` | Switching and generalized vector filter functions; χ quadrature with error estimates |
| `channels` | Pauli-transfer-matrix channels, amplitude damping, average gate fidelity |
| `sequences` | Free, Hahn, CPMG, XY4, XY8, UDD with feasibility, guard and grid validation |
| `simulator` | Finite-pulse Monte-Carlo propagation, noise-averaged channel, virtual-Z |
| `spectroscopy` | Synthetic Ramsey/Hahn/CPMG data, binomial-likelihood fits, held-out scoring |
| `optimizer` | CMA-ES (pycma 4.5.0) over gaps/phases with target-preserving phase projection |
| `evaluation` | Baselines, pre-registered selection, paired block bootstrap, Scenario B arms |
| `provenance` | Immutable run directories with manifests and SHA-256 checksums |
| `contracts` | Typed public data contracts (`docs/INTERFACES.md`) |
| `qua/` | SDK-free QUA schedule adapter: a template, **not hardware tested** |

```
src/ddopt/   library                      tests/    unit, integration, reproducibility, site tests
configs/     synthetic scenario configs   scripts/  experiment, report and site entry points
results/     immutable recorded runs      figures/  generated figures
report/      merged.tex (paper + supp.)   site/     website source (built to site/dist in CI)
qua/         gated QUA adapter            docs/     plan, conventions, physics, review, audits
```

## Physics conventions

ħ = 1; times in s; angular frequencies and detunings in rad/s; **two-sided** PSD
S₂(ω) = ∫ C(τ) e^{−iωτ} dτ in rad²/s; Y(ω) = ∫₀ᵀ y(t) e^{iωt} dt; χ = (1/2π) ∫ S₂ |Y|² dω;
W = e^{−χ/2} (Gaussian); pure-dephasing infidelity r = (1 − W)/3; amplitude damping γ = 1 − e^{−t/T₁}
with r_AD = (2 + γ − 2√(1−γ))/6; F_avg = (Tr R + 2)/6; fidelity graded against the ideal net control
unitary, plus virtual-Z where allowed. Full statement: [`docs/PHYSICS_CONVENTIONS.md`](docs/PHYSICS_CONVENTIONS.md);
derivations and measured tolerances: [`docs/PHYSICS.md`](docs/PHYSICS.md).

## Scientific integrity

- **Pre-registration.** Scenarios, seeds, baselines, the selection rule and metrics were committed before any optimization run ([`docs/EXPERIMENT_PLAN.md`](docs/EXPERIMENT_PLAN.md)). Deviations are logged there, including one plumbing smoke run that touched held-out seeds and the post-hoc exploratory ablations.
- **No mutable "latest".** The paper and website read only runs pinned in [`report/runs.json`](report/runs.json), verified by checksum. The website build fails if any of its numbers disagrees with the stored payloads.
- **Independent review.** A red-team pass re-derived the conventions, reproduced numbers bit-for-bit and found no critical defect; its high-severity finding is incorporated ([`docs/archive/REVIEW_FINDINGS.md`](docs/archive/REVIEW_FINDINGS.md)). Human review of the evidence ledger is pending.
- **Known limitations.** Synthetic Gaussian stationary noise; Scenario B models a deterministic shift only (no measurement-induced dephasing); T₁ during pulses is approximated. The public references were identity-checked against their arXiv records; publisher pagination and DOIs are not fully audited ([`docs/CITATION_AUDIT.md`](docs/CITATION_AUDIT.md)).

## Hardware status

**QM ran our protocol (14 Dec 2026); we have not run anything on hardware.** QM's data, report and code are in
[`hardware/`](hardware/README.md). The proposed node change in `hardware/qm_code/proposed/` was tested offline only
(the as-run arms' waveforms are identical to QM's; it was not compiled against QM's framework). `qua/` is our own
SDK-free schedule translator and never opens a connection. The earlier prospective protocol is
[`docs/HARDWARE_PROTOCOL.md`](docs/HARDWARE_PROTOCOL.md); the protocol QM actually ran is
[`docs/MID_EXPERIMENT_PROTOCOL.md`](docs/MID_EXPERIMENT_PROTOCOL.md).

## FAQ

**So CMA-ES doesn't work for dynamical decoupling?**
That is not what this shows. Under this synthetic model, with this parameterization (CMA-ES starts
from CPMG, ≤ 2000 evaluations, 256 training trajectories), the optimized sequences did not
generalize better than XY4/XY8. In the pre-registered scenario, XY8 is already at the physical floor.

**Why is the main result negative?**
Because the comparison was fair and held out. Training-set gains appeared and then vanished on
independent noise draws; see the convergence diagnostic in the paper.

**Can I trust a number in the paper or on the site?**
Each one maps to a run directory, a command and a commit in [`report/evidence_map.csv`](report/evidence_map.csv),
and `python -m ddopt.provenance verify` checks the stored data.

**Has any of this run on a real qubit?**
No. See [Hardware status](#hardware-status).

## Roadmap

1. With authorization, measure T₁, Ramsey, Hahn and CPMG decays and spectator phase during neighbour readout on the target device, to learn whether the decouplable colored component is large enough for optimization to matter at all.
2. Model measurement-induced dephasing as non-stationary noise and repeat Scenario B.
3. Regularize the optimizer (more training trajectories, robust objectives, starting from XY8) and pre-register a new held-out benchmark.

## Team

| | Affiliation |
|---|---|
| Christian De Zabala F. | Columbia University: Computer Science, Economics |
| Madeline Feldner | Columbia University: Computer Science, Statistics |
| Zarar Haider | Columbia University: Computer Science |
| Udaya Vijay Anand | Columbia University: Electrical Engineering |

The project was motivated by a Columbia University × Quantum Machines course project-ideas brief.
That brief describes other work and is not evidence of this implementation or of hardware access.
Individual contribution attributions await confirmation by all four authors.

## Citing

Use GitHub's **"Cite this repository"** button, which is generated from [`CITATION.cff`](CITATION.cff), or:

```bibtex
@software{quantum_dd_optimizer_2026,
  title   = {Quantum DD Optimizer: model-based dynamical decoupling under hardware timing constraints (synthetic study)},
  author  = {De Zabala F., Christian and Feldner, Madeline and Haider, Zarar and Vijay Anand, Udaya},
  year    = {2026},
  version = {0.1.1},
  url     = {https://github.com/udsy19/quantum-dd-optimizer}
}
```

## Contributing, releases, security

- [CONTRIBUTING.md](CONTRIBUTING.md): development setup, evidence rules, pull-request checklist
- [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md): expected behaviour
- [RELEASING.md](RELEASING.md) and [CHANGELOG.md](CHANGELOG.md): versioning and release procedure
- [SECURITY.md](SECURITY.md): private vulnerability reporting; never commit credentials or device configurations
- [docs/ABOUT.md](docs/ABOUT.md): project background

## License

[MIT](LICENSE) © 2026 Udaya Vijay Anand. Team material beyond this repository requires the authors' consent before publication.

## Editing the paper (GitHub and Overleaf)

**`report/merged.tex` is the single canonical manuscript** (main paper and supplement in one file).
Edit it on GitHub or in Overleaf. CI only compiles it and uploads artifacts; it never commits
anything back.

- The team's Overleaf project is linked to this repository via Overleaf's GitHub Synchronization.
  Sync is **manual both ways** (Overleaf **Menu → Integrations → GitHub**: pull before you edit,
  push when done). Set **Settings → Main document** to `report/merged.tex`.
- Without premium sync: upload `overleaf-project.zip` from the CI artifact (**New Project → Upload
  Project**) and bring changes back to GitHub in a PR.
- Never hand-edit numbers or the `% >>> BEGIN GENERATED` blocks; regenerate with the scripts and run
  `python scripts/manuscript.py check`.

Paper contributors and AI agents must read the
**[LaTeX and Overleaf editing guide](docs/LATEX_OVERLEAF_AGENT_GUIDE.md)** first. It covers the
exact sync steps, conflict handling, generated values, figures and build checks.
