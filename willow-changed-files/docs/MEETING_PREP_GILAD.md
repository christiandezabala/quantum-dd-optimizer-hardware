# Meeting prep: call with Gilad Sivan (Quantum Machines)

**When:** Mon Dec 14, 2026, 10:00–10:45 New York / 17:00–17:45 Israel (45 min, Zoom invite sent by Madeline)
**Who:** Gilad Sivan (QM); Madeline Feldner, Christian De Zabala F., Zarar Haider, Udaya Vijay Anand.
Kristina Callaghan is away. Prof. Hossein Soufiani will discuss hardware with Gilad in a
separate meeting.
**Status of everything we present:** simulation only. No hardware data, and no device values
except the published Willow numbers.

**Window convention for this call:** the **0.7 µs Willow window is the main study** (500 ns
readout + 160 ns reset, as in Google's surface-code experiments). The old **2 µs** window
appears only as a side comparison (Fig. W2 and §3b of the study doc).

## 1. What Gilad asked for, and where each answer is

| Gilad's request (email, Dec 9) | Answer | Where |
|---|---|---|
| State which state the ancilla and data qubit start in | §4 below | Fig. W1 |
| Simplify: measurement starts at t = 0, whole DD protocol during it | done in all new simulations | Fig. W1, `WILLOW_MEASUREMENT_WINDOW.md` §2 |
| Explain the final claim on the call | §7 below | Figs. W2–W5 |
| A textual explanation for each figure | §8 below (all figures in one place) | study doc §3 / §3b |
| An experiment for measurement-induced dephasing; he needs the pulse/gate circuit | proposal ready | Fig. W7, `MID_EXPERIMENT_PROTOCOL.md` |
| "Less is more": out-of-scope list is fine | kept: no leakage, charge noise, Purcell, thermal photons, multiple neighbors, bursts | study doc §2 |
| He will show his 1/f and ZZ results | listen; questions in §10 | — |

## 2. Agenda (45 min)

| Min | Item | What to show |
|---|---|---|
| 0–3 | Thanks; what changed since the email: Willow parameters, 0.7 µs window, readout from t = 0 | Fig. W1 |
| 3–13 | **Gilad: his 1/f and ZZ results** (let him go early; it may change what we present) | his slides |
| 13–16 | Initial states and the "sweep" approach | §4, §6 |
| 16–26 | Results and the final claim | Figs. W2 → W3 → W4 → W5; 1 min on the 2 µs comparison |
| 26–40 | **MID experiment proposal:** circuit, sweeps, controls, predicted signal, what we need back | Figs. W7, W6; protocol doc |
| 40–45 | Next steps, data format, follow-up date | §11 |

**Presenters** (to fill in): opening ___ · results/claim ___ · MID proposal ___ · notes ___

## 3. Screen-share order (open these files before the call)

1. `figures/fig_willow_circuit_sim.png` (W1): simulated circuit, 0.7 µs
2. `figures/fig_willow_window.png` (W2): 2 µs vs 0.7 µs
3. `figures/fig_willow_onef.png` (W3): 1/f sweep
4. `figures/fig_willow_zz.png` (W4): ZZ sweep
5. `figures/fig_willow_mid.png` (W5): readout-crosstalk sweep
6. `figures/fig_willow_mid_experiment_circuit.png` (W7): proposed hardware circuit
7. `figures/fig_willow_mid_hw_prediction.png` (W6): predicted hardware signal
8. Backup only: `fig_willow_*_T2us.png` (2 µs versions), `fig_benchmark.png`, `fig_robustness_b.png`

## 4. Initial states (answer to Gilad's question)

Both qubits are reset to |0⟩ before t = 0.

* **Ancilla A** is prepared in |0⟩ (identity), |1⟩ (X180) or |+⟩ (Y90). For |+⟩ the
  measurement projects A to |0⟩ or |1⟩ with 50/50 odds at t ≈ 0. We model that projection as
  instantaneous.
* **Data qubit D:** the headline metric is the average gate fidelity of D's idle channel,
  i.e. averaged over all input states of D. We also report the |+x⟩ input (prepared with Y90),
  because it is the dephasing-sensitive state, and it is the state used in the hardware
  proposal. D in |0⟩/|1⟩ only sees T1.
* **Timing (Gilad's simplification):** the readout of A starts at **t = 0**, and the DD window
  [0, 0.7 µs] on D lies entirely inside the measurement. There is no idle time before or after
  it. D is scored at t = T.

## 5. Window: 0.7 µs main, 2 µs comparison

* **0.7 µs is the main window:** Willow's 500 ns readout + 160 ns reset. All headline numbers
  below are at 0.7 µs.
* **2 µs (our earlier window) is a side comparison.** Every sweep was repeated at 2 µs
  (study doc §3b). Same picture, with larger errors (T1 floor 9.70·10⁻³ vs 3.42·10⁻³), and
  CMA-ES is never significantly better than XY4/XY8 there: largest ratio 1.03 [0.98, 1.09].
* **One-line takeaway:** shortening the window cuts every error about 3×, and a longer window
  makes the optimizer look worse, not better.

## 6. What "sweep" means (say this once, early)

* A **sweep of a parameter P** reruns the same simulation (or hardware experiment) with P
  stepped through a fixed list of values, chosen in advance, with everything else held fixed.
* We sweep what we cannot know without hardware: 1/f amplitude (×0.1–30), residual ZZ
  (0–1 MHz), ancilla state, measurement-induced ancilla flips (off/on), and crosstalk
  dephasing rate Γ_m (0–10⁶ s⁻¹). Each sweep is repeated at n = 4, 8, 16 pulses.
* The goal is to show the conclusion across the plausible range rather than at one guessed
  value. Nothing is fitted or optimized in a sweep, and every point is reported.
* In the hardware proposal, the readout **amplitude** and **length** are swept. That is how
  Γ_m is varied on a real device.
* Full table: `WILLOW_MEASUREMENT_WINDOW.md`, "What we mean by a sweep".

## 7. The final claim, explained

> *"Standard DD already handles single-qubit dephasing well, and any real benefit from
> optimization would come from the measurement-specific effects."*

**In one sentence:** for noise that acts on the data qubit alone and is slow compared with the
pulse spacing (1/f flux noise, static ZZ), XY4/XY8 already remove almost all of it. What's left
is T1 decay, which no π-pulse sequence can reduce. An optimizer could only win where the noise
has structure on the timescale of the pulse spacing, and the neighbor's readout is what creates
such structure.

**Step by step (0.7 µs numbers):**

1. **T1 sets a hard floor.** Amplitude damping over 0.7 µs with T1 = 68 µs costs
   1 − F_avg = 3.42·10⁻³ whatever pulses are applied. DD only fights dephasing.
2. **Canonical DD reaches that floor for slow dephasing.**
   * At Willow-calibrated 1/f, XY4/XY8 reach 3.57, 3.50 and 3.47·10⁻³ at n = 4, 8, 16 (W2).
   * Even at 30× more 1/f noise, n = 16 XY8 stays within 1.5·10⁻³ of the floor (W3).
   * This is Gilad's "T2 → 2·T1 for an isolated qubit" point, seen from the DD side.
3. **Static ZZ is just another slow shift.** With A sitting in |1⟩, ZZ is a constant offset
   that a single echo cancels. Up to 1 MHz, the best canonical sequence stays at 3.5–3.7·10⁻³
   (W4).
4. **Measurement makes the noise non-stationary and fast:**
   * the ancilla can flip during readout, so ZZ switches at a random time;
   * crosstalk photons ring up from t = 0 and give a time-dependent Stark shift;
   * photon shot noise is correlated over 2/κ ≈ 64 ns, comparable to the 44–175 ns pulse
     spacing at n = 16–4.

   This is the only regime where canonical DD stays clearly above the floor.
5. **What the simulations show there:**
   * Random ancilla flips: CMA-ES does **not** help (ratio 0.92–1.01).
   * Strong crosstalk (Γ_m = 10⁶ s⁻¹, n̄ ≈ 1): CMA-ES beats the canonical sequence at equal n
     by 10 % (n = 4) and 3 % (n = 8). This is exploratory: one training run, 2 of 12 optimized
     cells, and it does not reappear at 2 µs.
   * Simply using more pulses helps far more: n = 16 XY4 is 4.56·10⁻³ at Γ_m = 10⁵ s⁻¹, vs
     6.36·10⁻³ at n = 8.
6. **The defensible claim is narrower than "optimization helps for measurement":** canonical
   DD is sufficient on the 0.7 µs scale unless readout-crosstalk dephasing on the data qubit is
   strong (Γ_m ≳ 3·10⁵ s⁻¹ in our model). Whether real tunable-coupler devices are in that
   regime is a hardware question, and the MID experiment is designed to answer it.

**Caveats to say up front:**
* Everything is simulation.
* The crosstalk, ZZ, flip-rate and control-error values are assumptions.
* The 1/f amplitude is calibrated to Willow's T2,CPMG with an assumed 1 µs CPMG spacing.
* Our earlier "2–5 % at n = 4" gains (deterministic-shift model) did not survive ±100 ns
  readout-timing shifts.

## 8. Figure explanations (all in one place)

### Figures we emailed earlier

* **Benchmark (`fig_benchmark.png`), old generic model.**
  * Held-out infidelity of every arm (free, Hahn, CPMG, XY4, XY8, UDD, CMA-ES
    timing/phase/both) at equal n = 4, 8, 16, in the 2 µs window with 32 ns pulses.
  * The dashed line is the T1 + white-noise floor. XY4/XY8 sit on it, so the CMA-ES markers
    overlap them; the largest gain was about 1 % (ratio 1.011).
  * Scenario B panels add a known Stark-like shift and use virtual-Z.
* **Robustness (`fig_robustness_b.png`), Scenario B, n = 4.**
  * The controller assumes the nominal readout shift while we perturb (a) its amplitude
    ×0.8–1.2 and (b) its timing by ±100 ns.
  * Timing+phase CMA-ES loses its 2–5 % nominal advantage under timing shifts and becomes worse
    than XY4 + virtual-Z. Phase-only stays marginally better.
  * So the nominal gains were tuned to the exact readout timing.
* **Pulse-sequence diagram:** replaced by W1.

### New figures (0.7 µs main study)

* **W1, simulated circuit.**
  * Rows: A, A's readout resonator, D.
  * Reset; A prepared in |0⟩/|1⟩/|+⟩; D prepared in |+x⟩.
  * The readout tone starts at t = 0, and the DD sequence on D (XY8, n = 8 shown) runs entirely
    inside the 0.7 µs window. D is scored at t = T.
* **W2, 2 µs vs 0.7 µs** (1/f + T1 only).
  * Every error drops about 3× in the shorter window. XY4/XY8 sit on the T1 floor in both, and
    CMA-ES doesn't improve on them.
  * CPMG/UDD get worse with more pulses: Y-only pulses accumulate the 0.5 % amplitude error,
    which XY phase cycling cancels.
* **W3, 1/f sweep.** Infidelity vs 1/f amplitude (×0.1 to ×30).
  * Free evolution grows steeply (13.2·10⁻³ at ×1). XY sequences stay near the floor
    throughout.
  * CMA-ES at equal n is never meaningfully better.
* **W4, ZZ sweep.** One panel per ancilla state, ZZ 0–1 MHz, flips off (solid) and on (dashed).
  * Without DD, ZZ is catastrophic when A is in |1⟩ or |+⟩. Any DD sequence echoes it.
  * A residual remains only when A flips during readout at strong ZZ, and CMA-ES makes that
    worse, not better.
* **W5, readout-crosstalk sweep.**
  * Left: infidelity vs Γ_m for each arm.
  * Right: the CMA-ES-vs-canonical ratio with 95 % intervals.
  * The only noise that keeps DD off the floor. More pulses help most, and CMA-ES helps only at
    10⁶ s⁻¹ (exploratory).
* **W6, predicted hardware signal.** D's fringe amplitude (left) and Ramsey phase (right) vs
  readout length τ, for Γ_m = 0, 10⁵ and 10⁶ s⁻¹.
  * At τ = 700 ns and Γ_m = 10⁵ s⁻¹, the Ramsey amplitude drops from 0.963 to 0.912 and the
    phase moves by 0.26 rad. Both are measurable.
  * Echo/XY4/CPMG-8 recover part of the amplitude, which separates the Stark shift from photon
    shot noise.
* **W7, proposed hardware circuit.** See §9.

### 2 µs comparison figures (backup; study doc §3b)

* **W1′:** same circuit with T = 2 µs.
* **W3′ (1/f):** XY sequences are 3 % above the higher 9.70·10⁻³ floor at ×1, and 2× the floor
  at ×30. No CMA-ES gain.
* **W4′ (ZZ):** ancilla flips hurt more over 2 µs (33.8·10⁻³ at 1 MHz). CMA-ES is worse
  everywhere (down to 0.84×).
* **W5′ (crosstalk):** errors 6× larger than at 0.7 µs at Γ_m = 10⁵ s⁻¹. No significant
  CMA-ES gain (max 1.03 [0.98, 1.09]).
* **W6′:** with readout lengths up to 2 µs, the signal grows: Ramsey 0.784 → 0.664 at
  Γ_m = 10⁵ s⁻¹.

## 9. MID experiment: talking points (`MID_EXPERIMENT_PROTOCOL.md`)

* **Goal:** measure how much extra dephasing D suffers while A is read out, and separate the
  deterministic ac-Stark shift from photon shot noise, residual ZZ, and ancilla flips.
* **Circuit (W7):**
  1. Reset both qubits.
  2. Prepare A in |0⟩ or |1⟩, and D in |+x⟩ with Y90.
  3. At t = 0, `measure(A)` with amplitude a and length τ.
  4. During it, run one arm on D: Ramsey (nothing), echo, XY4, CPMG-8, or optional optimized.
  5. Wait for the resonator to ring down.
  6. Apply X90(φ) on D with φ swept, then measure D.
  7. Record A's outcome.
* **Sweeps:**
  * a ∈ {0, 0.25, 0.5, 0.75, 1.0, 1.2}·a_cal;
  * τ ∈ {200, 300, 500, 700, 1000} ns, with 1500/2000 ns optional for a stronger signal;
  * 4 arms × 2 A-states, interleaved.
  * Minimal version: a = {0, a_cal}, τ = {500, 700} ns, arms R/E/X4.
* **Controls:** a = 0; the tone detuned by several κ (separates photons from direct
  crosstalk); A in |0⟩ vs |1⟩ (ZZ); post-selection on A's outcome (flips).
* **Readout of results:**
  * fringe amplitude → Γ_m(a), expected ∝ a²;
  * fringe phase → Stark shift;
  * echo/DD vs Ramsey → how much is slow (refocusable) vs fast.
* **Decision rule for us:** Γ_m ≲ 10⁵ s⁻¹ at the operating amplitude → canonical DD suffices,
  stop optimizing. Γ_m ≳ 3·10⁵ s⁻¹ → test optimized DD on hardware.
* **What we need back:** P(D=0 | φ) per setting with shot counts; A's outcomes; calibration
  snapshot (T1, T2*, T2E of D; κ, χ if known; idle ZZ); pulse widths; a_cal.
* **Logistics to settle:** shot budget; whether `measure()` length and amplitude can be varied
  independently; how to run DD on D during a neighbor's `measure()`; data format.

## 10. Questions for Gilad

1. **1/f:** what do your flux-noise spectra look like (amplitude at 1 Hz, exponent α,
   high-frequency roll-off)? We can replace our T2,CPMG-calibrated amplitude directly.
2. **ZZ:** what magnitudes did you measure between neighbors without tunable couplers? Does ZZ
   fluctuate in time (TLS, neighbor relaxation)?
3. **Crosstalk:** is a readout-crosstalk dephasing rate of 10⁴–10⁶ s⁻¹ on a neighbor plausible
   on your hardware, or negligible?
4. **MID experiment feasibility:** see the logistics bullet in §9. What readout length and
   amplitude range is safe? Is 0.7 µs a realistic readout + reset window on your device?
5. **Data:** can you share raw or averaged data and the calibration snapshot? In what format?

## 11. Likely questions and short answers

* **Why 24 ns pulses?** Willow's XY rotations are 25 ns; we rounded to a multiple of an
  assumed 4 ns controller clock.
* **Where does the 1/f amplitude come from?** It is chosen so that CPMG with 1 µs spacing gives
  T2,CPMG = 89 µs with T1 = 68 µs. The spacing is our assumption, so we swept the amplitude
  ×0.1–30. His data would replace it.
* **Why do CPMG/UDD get worse with more pulses?** The 0.5 % amplitude error accumulates on
  Y-only pulses for states off the Y axis. XY phase cycling cancels it. This is a control
  effect, not dephasing.
* **Why isn't the Stark shift frame-corrected?** In a real readout the shift depends on the
  pulse and the ancilla state, so we made DD echo it. With a known shift, virtual-Z would remove
  most of it, which is what the old Scenario B showed.
* **Why is the ancilla projection instantaneous?** It is a simplification. Real collapse takes
  about 1/(measurement rate), and the |+⟩ case is the one it affects.
* **How solid are the CMA-ES gains?** Exploratory: one training run, 800 evaluations, and only
  2 of 12 cells. We would pre-register a confirmatory test only if hardware shows strong
  crosstalk.

## 12. After the call

* [ ] Send Gilad the MID protocol + circuit figure (W7) and the predicted-signal figure (W6),
  updated with anything changed on the call.
* [ ] Replace the assumed 1/f amplitude and ZZ range with Gilad's numbers if he shares them;
  rerun `python scripts/run_willow.py --exp one_over_f` / `--exp zz`.
* [ ] If he runs the experiment: fit Γ_m(a) and the Stark shift(a), put them into
  `configs/willow_measurement.json`, and rerun `--exp mid`.
* [ ] Log decisions and any change of plan in `docs/PROGRESS.md` and the Deviations section of
  `docs/EXPERIMENT_PLAN.md`.
* [ ] Agree on a follow-up date.
