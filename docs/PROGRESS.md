# Progress / evidence tracker

2026-10-26: Public project repository created by owner. Multi-agent research plan, honest scope and acceptance gates initialized. **No simulator or real QUA hardware tests are claimed.**

## Current state
- Research topic and publication plan: documented.
- Physics code: pending.
- Canonical sequence and simulator code: pending.
- Spectroscopy code / fit: pending.
- CMA-ES: pending.
- QUA backend validation: pending.
- Actual numerical results: pending.
- IQCC access and hardware data: unconfirmed.

Future progress entries must include file paths, executed commands and evidence.

## 2026-10-26 Phase 0 (lead)
- Environment: Linux x86_64, Python 3.13.17 venv, numpy/scipy/cma 4.5.0/matplotlib/pytest (see `requirements-lock.txt`); TeX Live installed from Ubuntu packages (pdflatex, latexmk).
- Created `pyproject.toml`, `src/ddopt/contracts.py`, `docs/INTERFACES.md`, `docs/PHYSICS_CONVENTIONS.md`, ADRs, CI workflow (`.github/workflows/ci.yml`, not yet observed running on GitHub — CI status UNVERIFIED).
- `results/` and `figures/` are now tracked (they are the evidence).
- Command: `python -m pytest -q` → 4 passed (contract tests only).
- Finding: master-prompt amplitude-damping infidelity formula `[3-2√(1-γ)-γ]/6` fails the γ=0 limit; using `(2+γ-2√(1-γ))/6` (to be derived/tested by Agent A).
- Parallel agents: spawned as subagents in isolated git worktrees (see later entries).

## 2026-10-26 Integration wave 1 (lead)
Agents ran as subagents in isolated git worktrees, merged by the lead with `git merge` (commits in `git log`).
- Agent E (QUA adapter, `qua/`): merged. SDK-free translator; `qm-qua` not installed in project venv → SDK test SKIPPED. Official docs site blocked (HTTP 403 via proxy); API names checked against the qm-qua 1.4.1 wheel. **No hardware access, no job submitted.**
- Agent F (provenance, CI, report skeleton, evidence map): merged; CI file conflict resolved in favour of F's superset. CI never observed running on GitHub (UNVERIFIED).
- Agent B (sequences, simulator): merged.
- Agent A (noise, filters, channels, `docs/PHYSICS.md`): merged. Confirmed AD infidelity `(2+γ−2√(1−γ))/6`; master-prompt formula rejected (fails γ=0). Fixed one-sided PSD conversion in conventions (S1(f)=2·S2(2πf)).
- Agent D (optimizer, evaluation): merged.
- Lead: `src/ddopt/scenarios.py`, `scripts/calibrate_scenario_a.py` → `configs/scenario_{a,b}.json` (synthetic; A=5.93e9, σ=1.236e5 rad/s, S0=1e4 rad²/s), `tests/test_integration.py`.
- `python -m pytest -q` after merging D: **213 passed, 1 skipped** (skip = QUA SDK absent).
- Gate G3: `python scripts/run_g3_validation.py --n-traj 64000` → `results/g3_validation_20261026T231608Z_cbfe38b59354/`. All 5 cases (FID, Hahn w=32ns, CPMG-8 w=32ns, Hahn/CPMG-8 instantaneous) within 1.96·SE (|z| ≤ 0.95). Manifest records a dirty tree (an uncommitted test file existed at run time).

## 2026-10-26 Integration wave 2 + experiments (lead)
- Agent C (spectroscopy) merged (two commits; last 65edd4c). Container restart killed C's long pipeline run and the lead's benchmark chain; Scenario B had already completed and checksum-verified. Lost runs were re-launched; nothing was reconstructed by hand.
- Recorded runs (immutable, `results/<run_id>/`, checksums verified by `python -m ddopt.provenance verify`):
  - `benchmark_scenario_a_20261026T232517Z_1bd28ade742a` — `python scripts/run_benchmark.py --scenario scenario_a` (pre-registered).
  - `benchmark_scenario_b_20261026T234545Z_ad7b16de1c23` — `--scenario scenario_b --robustness` (pre-registered).
  - `benchmark_scenario_a_T4us_20261026T235309Z_da0c18904bc7` — `--scenario scenario_a --T 4e-6` (pre-registered alternate window).
  - `spectroscopy_scenario_a_20261026T235246Z_8b272601c344` — `python scripts/run_spectroscopy.py` (pre-registered seeds 5001-5003).
- Headline (synthetic only): in Scenario A no CMA-ES mode beats the training-selected canonical baseline (XY4/XY8) on held-out seeds; XY8 sits at the analytic T1+white floor. Scenario B: phase-only ties; timing+phase at n=4 is 2–5 % better than XY4+virtual-Z in all three training runs (CIs >1); n=8,16 ties/worse. T=4 µs: timing+phase is 2–7 % worse at n=8,16 (overfitting).
- Spectroscopy: full Gaussian model parameters all inside 95 % CIs; held-out RMSE 1.15× shot floor, coverage 0.934; T2*, T2_Hahn CIs narrowly exclude truth for this seed. Telegraph control at Scenario A parameters is near-Gaussian (weak misspecification test).

## 2026-10-27 Red-team review and resolution (lead)
Agent G review: `docs/archive/REVIEW_FINDINGS.md` (no critical finding; reproduced XY8/CPMG n=8 seed-9001 values bit-for-bit, two G3 rows, the spectroscopy MLE; 11/11 checksums OK).
- H1 (Scenario B n=4 timing+phase gain not robust to readout-timing shifts): CONFIRMED by lead from stored payload; report abstract/results/discussion rewritten; new `report/generated/robustness_table.tex` (all n, both modes, all 3 runs) and n=4 robustness figure. Only phase-only n=4 stays marginally better in 10/10 perturbations (model-specific).
- M1 (phase-only does not rediscover XY4/XY8): CONFIRMED (n=4 phases a,ā,ā,a); wording fixed.
- M2 (post-hoc highlighting, CI wording, "no improvement" wording): fixed; one Scenario A run at n=4 is 1.1 % better with CI including 1 — stated.
- M3 (spectroscopy favourable-test disclosure): added to report.
- M4: PROV-02 ledger row corrected; G3 wording now "SE 0.52–0.56 %" (macro); bench caption SE computed from data (≤1.5 % pooled, ≤3.5 % per seed). Ledger rows stay UNVERIFIED pending human review.
- M5 (P5.2 drift/rise-time/quantization robustness not run): disclosed as NOT RUN.
- M6 (manifest git SHA captured at end, dirty runs without diff): disclosed; `ddopt.provenance` now stores the tracked diff for dirty trees and all experiment scripts record `git_at_start` (applies to future runs; existing runs unchanged).
- L5 stale stub removed; L6 title no longer says "Hardware-Aware", figure fonts enlarged, page-count rule stated; L2/L3/L4 disclosed.
- After fixes: `python -m pytest -q` → 249 passed, 1 skipped (QUA SDK absent). Report builds with no undefined refs/overfull boxes; main text ≤7 pages, references on p. 8.

## Open blockers (require human action)
- Citation metadata: arxiv.org, doi.org, api.crossref.org, journals.aps.org blocked by the environment network policy → all references UNVERIFIED (`docs/CITATION_AUDIT.md`).
- GitHub Actions CI never observed running (UNVERIFIED).
- No IQCC/hardware access or authorization; QUA adapter is a template, SDK not installed, nothing executed.
- Author list, affiliations, contributions and AI-use statement: PENDING team.
- Gate G9 requires human sign-off of the evidence ledger.

## 2026-10-27 Website, repository polish and reconciliation with `main` (lead)
- Website (online paper) `site/` + `scripts/build_site.py` + `.github/workflows/pages.yml`; `tests/test_site.py` (8 tests). Lead screenshot QA at 375/390/1440 px light/dark: fixed a 65 px horizontal overflow from unrendered inline math; no console errors.
- Repo docs: README, CONTRIBUTING, SECURITY, CHANGELOG, RELEASING, CITATION.cff, docs/ABOUT.md, issue/PR templates, release workflow, packaging metadata.
- GitHub Actions observed for the first time: CI run 72 on this branch FAILED on Python 3.11 (`SyntaxError: f-string expression part cannot include a backslash` in `scripts/make_report_artifacts.py`, a 3.12+-only construct). Fixed; all files compile with python3.11 and the full suite passes under a fresh 3.11 venv (257 passed, 1 skipped) and 3.13 (257 passed, 1 skipped).
- Merged `origin/main` (IEEE report work by the owner, squashed history): report/*, `scripts/build_report.sh`, `ci.yml` taken from main; README/pyproject/generator fix kept from this branch. Author list (Christian De Zabala F., Madeline Feldner, Zarar Haider, Udaya Vijay Anand; Columbia) propagated to CITATION.cff, pyproject, README and site. `bash scripts/build_report.sh` → main.pdf 5 pages (limit 6), appendix.pdf 6 pages. Pages/release workflows now install `texlive-publishers` (IEEEtran) and `poppler-utils`.

## 2026-10-27 IEEE report fixes from the release review (owner-authorized)
Addresses `docs/archive/RELEASE_REVIEW.md` S1-S15 / N1-N9 and `docs/archive/EVIDENCE_REVIEW.md` rows 9 and 17. No result, run or ledger status changed; all ledger rows stay `PENDING`/`UNVERIFIED`.
- Wording: Scenario A "sub-percent differences" -> largest ratio `\BenchAFourBothRatioHi` (1.011), gains at most about 1 %; ablation "fails to beat XY8" -> under 0.5 % at n=8 (`\AblColoredEightPhaseRatioHi`, `\AblNoToneEightBothRatioHi`, both 1.004) and large losses at n=16 (0.394-0.566), in results and discussion; dirty-run limitation now names the 5 of 11 pinned runs whose manifests record `git.dirty=true` (spectroscopy, T=4 us benchmark, no-amplitude-error and no-T1 ablations, test-suite record) and states that checksums prove file integrity only. Values re-read from the checksum-verified payloads/manifests before editing.
- New generated macros `\PinnedRunsTotal`, `\PinnedRunsDirty`, `\PinnedRunsDirtyList` (ledger row `GEN-ProvenanceDirtyRuns`, from the run manifests); `scripts/build_site.py` re-derives them in its macro cross-check.
- Figures regenerated from stored runs by `python scripts/make_report_artifacts.py`: printed-size figures, text >= 7 pt, TrueType fonts (no Type 3), deterministic PDFs; new `figures/fig_benchmark_ratio.*` (main Fig. 2: ratio with bootstrap CIs, timing-only omitted and stated); supplement benchmark figure now plots timing-only; (a)/(b) panel labels.
- Layout: no doubled heading punctuation, 2+2 author block, date in the title block, S-numbered supplement (Fig./Table/eq./[S1]), breakable run ids and paths, no line ending in "https:", no stranded heading, no OT1/ptm/m/scit warning.
- Build: `bash scripts/build_report.sh` -> main 5 pages, appendix 7, combined 12; 0 Type 3 fonts; 0 overfull boxes; no undefined refs. `python -m pytest -q` -> 265 passed, 1 skipped (QUA SDK absent); `python scripts/make_evidence_map.py --check` -> ok (236 claims).
- Not changed: N3, N6, N7, N9 (acceptable as is); N4 (Tong2026 author list is unverified in `docs/CITATION_AUDIT.md`, kept as "et al."); N8 (abstract is at the word limit).

## 2026-10-28 Midterm report finalization: single canonical manuscript (report-only PR)
- **Source of truth:** `report/merged.tex` is now the one human-edited manuscript (main paper + S-numbered supplement). `report/main.tex`, `report/appendix.tex`, `report/sections/*` and `scripts/make_merged_overleaf.py` removed. Generated numbers/tables are embedded verbatim between `% >>> BEGIN GENERATED` / `% <<< END GENERATED` markers; `scripts/manuscript.py check` fails on divergence, `sync-generated --write` updates only the blocks. CI no longer commits anything (`contents: read`, concurrency group); PDFs are untracked CI artifacts.
- **Generator:** `scripts/make_report_artifacts.py` no longer stamps a commit SHA (regeneration from the pinned runs is byte-identical; verified: all figures unchanged except the intentional `fig_convergence`). New macros `BenchA*HeadroomPct`, `ConvBestBaselineTrain`, `ConvTimingXY*Final`; new `report/generated/main_table.tex` (main-paper Table I). Ledger: 242 claims.
- **Fig. S2 (formerly S4) provenance finding:** the stored run `convergence_scenario_a_n8_20261026T235358Z_a8cb70bbe957` records `base_phases="xy"` for the timing-only rows and the best sequences carry the XY8 phase pattern; `scripts/run_convergence.py` explicitly runs "timing-only optimisation started from XY phases". The curve was correctly computed but is a different exploratory configuration from the pre-registered timing-only arm (CPMG-Y phases, confirmed in the benchmark payload). Legend and caption now say so; figure regenerated from the stored run.
- **Science text:** explicit Scenario A headroom bound (XY8 within 1.3 % of the T1+white floor at n=16, 6.4 % at n=4), frozen 256-trajectory objective limitations (no filter-function objective was run), timing-only CPMG-Y confound, Scenario B scope, dirty-run limitation (manifests unchanged), spectroscopy identifiability; duplicated model/methods/discussion removed from the supplement.
- **Bibliography:** full author names, Tong2025 uncorroborated article number removed; per-field provenance and UNCONFIRMED items in `docs/CITATION_AUDIT.md` (primary hosts unreachable from the sandbox).
- **Validation (local, Python 3.13.17):** `python -m pytest -q` -> 313 passed, 1 skipped (QUA SDK absent). `PYTHON=python3 bash scripts/build_report.sh` in a clean copy -> exit 0, `merged.pdf`/`combined_report.pdf` 9 pages = main 5 + supplement 4; Overleaf ZIP compiles standalone and from the repo root; 0 undefined refs, 0 overfull boxes, 0 Type 3 fonts, 0 duplicate PDF anchors. All 9 pages rendered and inspected.
- **Blocked:** deleting `claude/focused-archimedes-4i4x55` (0 unique commits, ancestor of main) was refused by the session's git proxy; needs the owner (GitHub UI).

## 2026-12-13 Willow re-target and measurement-window experiments (exploratory)
- Mentor feedback (Gilad Sivan, Quantum Machines, Dec 9): simplify so the readout starts at t = 0 with DD entirely inside it; state initial states of ancilla and data; run 1/f and ZZ experiments; design a measurement-induced dephasing experiment; add text to every figure.
- New: `src/ddopt/measurement.py`, `tests/test_measurement.py` (8 tests), `configs/willow_measurement.json`, `scripts/run_willow.py`, `scripts/make_willow_figures.py`, docs `WILLOW_MEASUREMENT_WINDOW.md`, `MID_EXPERIMENT_PROTOCOL.md`, `MEETING_PREP_GILAD.md`; supplement section `supp:willow` in `report/merged.tex`.
- Runs (all `git.dirty = false`): `willow_window_20261213T231917Z_5768392eae1b`, `willow_one_over_f_20261213T231942Z_21d6b23c1cba`, `willow_zz_20261213T232105Z_eca01d94755e`, `willow_mid_20261213T232009Z_926e3a8cfa5d`, `willow_mid_hw_20261213T232155Z_fe0c9bddda45`.
- Result: at 0.7 us XY4/XY8 sit on the T1 floor for 1/f and static ZZ; CMA-ES helps at equal n only for strong readout-crosstalk photon noise (Gamma_m = 1e6/s: ratios 1.10 at n = 4, 1.03 at n = 8; exploratory).
- Validation: `python -m pytest -q` -> all non-LaTeX tests pass; the two LaTeX compile tests fail in this container only because `IEEEtran.cls`/bst are not installed (pre-existing, unrelated). `python scripts/manuscript.py check` passes. The new supplement section was compiled under `article` to check its LaTeX; full IEEE build left to CI.
- 2026-12-13 (later): on request, every Willow sweep was rerun in the original 2 us window (`run_willow.py --T 2e-6`; runs `willow_{one_over_f,zz,mid,mid_hw}_T2us_*`, all `git.dirty = false`; a first attempt was discarded unexamined-for-claims because the figure script was edited mid-run, which marked the manifests dirty). Result: CMA-ES never significantly better at 2 us (max ratio 1.03 [0.98, 1.09]). Added the "sweep" definition to `WILLOW_MEASUREMENT_WINDOW.md`.

## 2026-12-14 Hardware data (QM) and Scenario C (lead: Christian De Zabala F., with Claude)
- QM (Gilad Sivan) ran the measurement-induced-dephasing protocol on two fixed-frequency transmon pairs and shared data,
  code and report. Copied verbatim to `hardware/data/` (fit CSVs, QM_mid_report.pdf), `hardware/raw/` (A|+> single shots)
  and `hardware/qm_code/`. Large raw grids (`chip2_grid_raw.nc`, 76 MB) are not committed. **This is QM's hardware run, not ours;
  no optimized or whole-window DD arm has run on hardware (G7 still open for those arms).**
- Analysis (`hardware/analysis/`, outputs in `hardware/results/`):
  - `readout_phase_model.py`: linear-resonator Stark model, g0/g1 fitted on Ramsey only; held-out E/XY4/CPMG-8 phase RMSE
    chip 2 0.10-0.14 rad vs 0.28-0.47 rad for "no phase"; chip 1 at noise level.
  - `zz_relaxation_check.py`: zero-parameter ZZ x T1_A model of chip 2's tone-off A|1> deficit (shape right, level 0.08 high).
  - `plus_postselect.py`: A|+> conditional fringes from single shots; chip 2 tau=4416 ns: C 0.21-0.46 -> 0.70-0.74 with
    outcome-conditioned VZ.
  - `validate_scenario_c.py`: Scenario C model vs A|+> runs (not used to build it). One binary choice (zeta sign vs g) made here.
- Scenario C (`src/ddopt/scenario_c.py`, `configs/scenario_c_chip{1,2}.json`, `scripts/run_scenario_c.py`): pre-registered
  protocol written to each run dir before evaluation. Runs pinned in `report/final/runs_final.json`. Decision: no room for
  optimized DD on either chip (best ratio 1.045 [1.018, 1.076], 79% wins on chip 2; rule needs >=1.05 and >=90%).
  Whole-window canonical DD + calibrated VZ beats the as-run protocol by ~2.3x in the model.

## 2026-12-14/15 Final report, protocol-exact emulation, repository cleanup (lead: Christian De Zabala F., with Claude)
- Willow re-target code was missing from GitHub on 14 Dec (checked all branches of both repositories); the owner pushed it to
  the fork's `main` the same evening as `willow-changed-files/` (commit d7cadaf). It was merged and moved into place
  (`src/ddopt/measurement.py`, `scripts/run_willow.py`, `scripts/make_willow_figures.py`, `configs/willow_measurement.json`,
  `tests/test_measurement.py`, `figures/fig_willow_*`, nine `results/willow_*` runs, three docs); all nine runs pass
  `ddopt.provenance.load_run` checksum verification, and the report now cites them directly.
- `src/ddopt/mid_twin.py` + `scripts/run_mid_twin.py`: shot-level emulation of QM's node 06w (same settings, pi centres from
  QM's `arm_window`, cal arms, 8 phases, QM's shot counts, A-dependent D readout, A's single-shot I), analysed with QM's
  unmodified `analyse()`. Validation against QM's grid and A-in-|+> data, predictions for the proposed whole-window arms.
- `hardware/qm_code/proposed/`: the minimal node change (whole-window arms, custom arms), marked PROPOSED; offline test shows
  the as-run arms' waveforms are identical to QM's. Not compiled against QM's framework.
- Report: `report/merged.tex` is now the final report (IEEE conference, one file, paper <= 6 pages + supplement), dated
  15 Dec 2026. The midterm version is git commit `3f61eaf`. New tables/figures from `scripts/make_final_artifacts.py`
  (pinned runs: `report/runs_final.json`). The earlier standalone draft (`report/final/`) was removed.
- Cleanup: QM files renamed without upload prefixes; QM's figures and fit `.nc` files added under `hardware/data/`;
  superseded Scenario C runs removed (identical later runs kept); midterm review documents moved to `docs/archive/`;
  `docs/MID_EXPERIMENT_PROTOCOL.md` (the protocol QM ran) added; README rewritten for the final state.
- Environment note: `tests/test_manuscript.py` previously failed here only because `texlive-publishers` (IEEEtran) was not
  installed; with it installed the manuscript builds.

## 2026-12-14 (evening) Report rewrite for the broader project scope
- `report/merged.tex` main paper rewritten in the structure of the October checkpoint: introduction, research questions
  RQ1-RQ6, scope, related work, a general formulation of the DD problem (switching function, filter, frame correction,
  metric, floor/headroom, non-additivity), methods, results in simulation, hardware measurements, Scenario C as the third
  benchmark scenario, a section addressed to Quantum Machines (the re-created experiment, proposed program change,
  predictions, pass/fail criterion) and a list of what we need from QM. Same numbers and runs; no new computation.
- Wording: plain-language definitions; QM named as the institution in the hardware section (individual thanked in the
  acknowledgements only); the project's own checkpoint documents are described as stages, not cited.
  `Midterm2026` and `PreRead2026` removed from `report/refs.bib`.
- Main paper 6 pages (limit 6) + 8-page supplement; `manuscript.py check` passes; tests 321 passed, 1 skipped.

## 2026-12-14 (night) Report restructured around the hardware pipeline
- Title: "Model-Based Optimization of Dynamical Decoupling During Mid-Circuit Measurement: Hardware-Calibrated Noise
  Models and Reproducible Baselines" (platform-agnostic; superconducting-specific wording limited to the device model).
- Main paper reorganised as a pipeline (characterize, fit, back-test, floor/headroom, pre-registered benchmark, next
  experiment) with Part I (synthetic, RQ1-RQ4) and Part II (hardware-calibrated, RQ5-RQ8). RQ5-RQ8 follow the team's
  call notes: which errors the hardware shows, whether they add and which is easiest to remove, whether the optimizer
  beats canonical sequences under them, and how pulse number/placement and pulsed vs continuous decoupling matter.
- New generated table `report/generated/scenc_pulses.tex` (infidelity vs pulse count, from the pinned Scenario C runs);
  budget and decision tables moved into the main paper. Section for QM rewritten formally; "what we need" replaced by
  "Proposed next steps". Continuous decoupling stated as untested.
- Page cap raised from 6 to 10 main pages by the project owner (`scripts/build_report.sh`, docs). Main paper 8 pages +
  7-page supplement; manuscript check passes.
- 2026-12-14 (late): "is the total error the sum / which is easiest to remove" (a question from the QM call, not a
  research question) removed from the RQ list and its section dissolved; the error budget and the cost ranking of
  corrections are now part of the Scenario C results and the discussion (RQs renumbered: Scenario C = RQ6, pulse
  number/placement/continuous = RQ7). Continuous-decoupling paragraph opens with "only pulsed decoupling was applied".
  `QMReport2026` reduced to author, title, "Internal report", year.

## 2026-12-15 Final report revisions (owner review)
- Title adds "Qubit" ("During Mid-Circuit Qubit Measurement"); author names bold; page numbers bottom-centre on every page.
- Introduction: "standard procedure" wording; broader question of a cross-platform procedure; "Project progression".
- RQ5 (which errors the readout imposes) removed with its answer paragraph; RQs renumbered (Scenario C = RQ5, pulses = RQ6).
  Scope no longer carries the "not yet on hardware" sentence; that point now sits in Proposed next steps with the reason
  (needs scheduled, sustained access to QM's devices and QM-side drive calibration).
- Related work rewritten (foundations; DD as a compiler/control service: Tripathi2022, Das2021, Seif2024, Coote2025,
  Mundada2023, LaRose2022; mid-circuit measurement errors: Rudinger2022, Hothem2025, Singh2023, Yan2013; positioning
  vs QUAlibrate2025). Metadata checks in docs/CITATION_AUDIT.md.
- Sec. VII.c: chip-2 A-in-|+> contrasts verified against hardware/results/plus_postselect.json (no-correction 0.21-0.46,
  tone off 0.72-0.85, feedforward 0.70-0.74) and labelled as readout-corrected absolute contrast; Fig. 1 caption fixed
  (tone-off values are black ticks, not bars); Sec. VI adds the relative contrast 0.28-0.59; re-creation section states the
  per-sequence overestimate (Ramsey/echo within 0.08, XY4/CPMG-8 by 0.16-0.20) instead of "about 0.15".
- Next steps: Gamma_m item folded into the hardware test; continuous decoupling and cross-platform procedure expanded;
  short "Toward a standard procedure" paragraph in the conclusion. Supplement repository pointers shortened.

## 2026-12-15 — final report: course-spec content added to the research structure
- Kept the research report's structure, section names and flow; added the course-spec content within it: who bears the
  cost and what it costs (Introduction, with IBM QPU pricing), where AI and quantum come in (Approach), position in the
  stack (Sec. IV, Fig. 1), the strongest baseline (Baselines), and a new section "Commercial validation and use"
  (validation by QM, users and buyers, why now, stage of development) before the proposed next steps.
- Shortened to 8 main pages including references: condensed related work, abstract, next steps and discussion; moved the
  error-source, error-budget and pulse-count tables to the supplement (Appendix F); dropped redundant arXiv URLs from
  references to published papers.

## 2026-12-15 (evening) — language and structure revision of the final report
- Removed every em-dash and semicolon from the paper (main text, supplement, generated captions, figures); colons remain only
  in math and the IEEE paragraph headings. Abstract and index-term headers no longer use dashes; repeated author names in the
  bibliography are printed in full; empty table cells read "n/a" or "none".
- Plain scientific wording throughout ("standard DD is good enough" instead of "no headroom"; "pulse schedule" spelled out).
- Abstract states the research question directly and reports the synthetic result as a finding.
- Project progression rewritten as Stages 1 to 5. Research questions reduced to three (old RQ3, RQ5, RQ6 renumbered RQ1 to
  RQ3); the simulator and fitting checks remain as a validation paragraph in Part I.
- Scope lists the tuned variables (pulse times and phases), the swept variable (pulse count) and the fixed ones.
- Willow paragraph shortened and illustrated with a new figure (`fig_decision_rule`, from run
  willow_mid_20261213T232009Z_926e3a8cfa5d) showing the optimization gain against Gamma_m, the decision bands and QM's bound.
- Acceptance criterion now states that its 0.2 margin equals the largest error of the re-created experiment.
- References with more than four authors use "et al."; main paper is 8 pages including references.
