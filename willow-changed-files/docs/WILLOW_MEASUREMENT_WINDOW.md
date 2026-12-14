# Willow re-target: DD on a data qubit during an ancilla measurement

**Status: simulation only. No hardware, no measured device data.** Every number below comes
from one of the five pinned, checksum-verified runs listed at the end. Rerun them with
`python scripts/run_willow.py --exp <name>`, and redraw the figures with
`python scripts/make_willow_figures.py`.

This study makes the changes agreed with Gilad Sivan (Quantum Machines) by email on Dec 8–9, 2026:

1. Re-target the generic transmon model to a **tunable-flux, tunable-coupler device**, using
   Google's published Willow numbers as the reference.
2. Replace the old **2 µs** idle window with the **0.7 µs** surface-code measurement window
   (500 ns readout + 160 ns reset), and compare the two in simulation.
3. **Say which state each qubit starts in.** The readout starts at **t = 0**, and the whole DD
   protocol runs *during* the measurement.
4. Run experiments specific to **1/f flux noise** and **residual ZZ**.
5. Design a **measurement-induced dephasing (MID)** experiment that Gilad can run on his
   hardware (see [`MID_EXPERIMENT_PROTOCOL.md`](MID_EXPERIMENT_PROTOCOL.md)).
6. Give **every figure a textual explanation** (below and in
   [`MEETING_PREP_GILAD.md`](MEETING_PREP_GILAD.md)).

## What we mean by a "sweep"

A **sweep of a parameter P** means running the same simulation (or the same hardware
experiment) several times. Each time, P is set to the next value in a fixed list, chosen
before any results were seen. Everything else stays the same: device, window, pulse width,
sequences, training seeds and held-out test seeds. The result is a curve of "outcome vs P".

We sweep a parameter when its true value on the hardware is unknown or device-dependent.
Readout crosstalk is the clearest case. Instead of guessing one value, we cover a range that
brackets the plausible values and report how the conclusion changes across it. A sweep is
**not** a fit and **not** an optimization: no value of P is picked as "best", and every point
in the list is reported.

| Sweep (P) | Values | Unit | Physical meaning | Held fixed |
|---|---|---|---|---|
| Window length T | 2, 0.7 | µs | idle/measurement window | everything else |
| 1/f amplitude scale | 0.1, 0.3, 1, 3, 10, 30 | × Willow-calibrated A | how noisy the flux line is | ZZ = 0, no readout crosstalk |
| Residual ZZ ξ/2π | 0, 30, 100, 300, 1000 | kHz | coupler not perfectly nulled | 1/f at ×1, no crosstalk |
| Ancilla state | \|0⟩, \|1⟩, \|+⟩ | — | what the ancilla holds when readout starts | (crossed with the ZZ sweep) |
| Measurement-induced transitions (MIT) | off; on (1→0 at 1/2 µs, 0→1 at 1/20 µs) | — | readout kicks the ancilla during measurement | (crossed with the ZZ sweep) |
| Crosstalk dephasing rate Γ_m | 0, 10⁴, 3·10⁴, 10⁵, 3·10⁵, 10⁶ | s⁻¹ | readout photons leaking onto the data qubit | ZZ = 0, 1/f at ×1 |
| Readout length τ (hardware proposal) | 100–1000 (0.7 µs study), 200–2000 (2 µs study) | ns | how long the readout pulse is on | Γ_m (one curve per value) |
| Pulse count n | 4, 8, 16 | — | number of DD π pulses | every sweep above is repeated at each n |

In the hardware proposal the same idea applies to knobs on the instrument: sweeping the
readout **amplitude** a over {0, 0.25, …, 1.2} × a_cal is how Γ_m is varied on a real device.

## 1. Device and window (config `configs/willow_measurement.json`)

| Quantity | Value | Source |
|---|---|---|
| T1 (data and ancilla) | 68 µs | Willow mean, arXiv:2408.13687 |
| T2,CPMG | 89 µs | Willow mean, *used only to calibrate the 1/f amplitude* |
| Window T | 0.7 µs (old: 2 µs) | ≈ Willow 500 ns readout + 160 ns reset |
| π-pulse width | 24 ns, square, starts on a 4 ns grid, 4 ns guard | Willow XY rotations are 25 ns on the 105-qubit chip; rounded to the assumed 4 ns tick |
| 1/f flux noise | S(ω) = A/|ω|, 2π·1 Hz to 2π·200 MHz, A = 2.87·10¹⁰ rad²/s² | **assumption**, calibrated as below |
| Control error | per-trajectory amplitude error, std 0.5 % | **assumption** |

**1/f calibration rule:** choose A so that a CPMG train with 1 µs pulse spacing (89 pulses)
decays to 1/e at 89 µs together with T1 = 68 µs, i.e. exp(−T/2T1 − χ/2) = e⁻¹. This gives
χ_target = 0.691. The 1 µs spacing is our assumption because the Willow paper does not give
the CPMG spacing. The resulting Ramsey χ is 0.059 at 0.7 µs and 2.6 at 5 µs (T2* ≈ 4.4 µs).
Experiment `one_over_f` sweeps A from ×0.1 to ×30 so the conclusions do not depend on this one
calibration. Once Gilad's measured 1/f spectra are available, they replace it.

## 2. Initial states and timeline (Fig. `fig_willow_circuit_sim`)

![simulated circuit](../figures/fig_willow_circuit_sim.png)

**Fig. W1 — the simulated circuit.** Both qubits are reset to |0⟩ before t = 0.

* **Ancilla A** is then prepared in |0⟩ (identity), |1⟩ (X180) or |+⟩ (Y90). For |+⟩, the
  measurement projects A at t ≈ 0 onto |0⟩ or |1⟩ with probability ½ each; the model treats
  that projection as instantaneous.
* **Data qubit D** is prepared and then idles. The headline metric is the average gate
  infidelity 1 − F_avg of D's channel over [0, T]. That is the error averaged over all input
  states of D, so it does not depend on one choice of preparation. We also report the fidelity
  of the dephasing-sensitive input |+x⟩ (D prepared with Y90), which is the state the hardware
  experiment uses. Inputs |0⟩/|1⟩ of D only see T1.

At **t = 0** the readout tone on A's resonator starts. The **whole DD sequence on D runs inside
[0, T]**, with no idle time before or after the readout. At t = T, D's channel is scored
against the ideal identity (up to the Pauli frame of the sequence).

Inside the window, D sees three effects:

1. 1/f flux noise.
2. **Residual ZZ**, a shift of ξ whenever A is in |1⟩. The shift is static if A stays put. It
   becomes time-dependent if A decays (T1 = 68 µs) or undergoes a **measurement-induced
   transition (MIT)**. Our "MIT on" setting uses 1→0 at 1/(2 µs) and 0→1 at 1/(20 µs).
3. **Readout-crosstalk photons** in D's resonator, which ring up from t = 0 with
   κ/2π = 5 MHz and χ/2π = 0.3 MHz. They give a deterministic ac-Stark shift 2χn̄(t) plus
   photon shot noise. The shot noise is an OU process with correlation time 2/κ ≈ 64 ns, and
   its strength is set by the steady-state dephasing rate Γ_m = 8χ²n̄/κ. The Stark shift is
   *not* frame-corrected, so DD has to echo it.

All three are added as classical detuning trajectories (`src/ddopt/measurement.py`). The
simulator, CMA-ES optimizer and held-out evaluation are unchanged.

**Protocol for every condition:** baselines (free, Hahn, CPMG, XY4, XY8, UDD) use the same n,
T, width, guard and grid. The strongest canonical sequence is selected **on training draws
only** (seed 101, 256 trajectories). CMA-ES (timing+phase, 800 evaluations, optimizer seed 1)
starts from CPMG. Scoring uses **held-out** seeds 9001–9003 with 1024 trajectories each, paired
across arms. The intervals shown are pooled paired-bootstrap 95 % CIs; they cover Monte-Carlo
error within the model only.

**Out of scope (agreed):** ancilla leakage, charge noise, Purcell decay of D, thermal photons,
multiple neighbors, correlated bursts.

## 3. Results and figure explanations

### W2. Old 2 µs window vs Willow 0.7 µs window (`willow_window_…`)

![window](../figures/fig_willow_window.png)

**Fig. W2.** The plot shows held-out infidelity (×10⁻³) of each DD family at equal pulse count
n, for the old 2 µs window (left) and the Willow 0.7 µs window (right), under Willow 1/f + T1
only. The dashed line is the T1 floor (amplitude damping alone: 9.70·10⁻³ at 2 µs and
3.42·10⁻³ at 0.7 µs). The title of each panel gives the free-evolution infidelity (76.1·10⁻³
and 13.2·10⁻³). Pink bars are CMA-ES, which was run at n = 4 and 8 only.

**What it shows:**

* Shortening the window cuts every error by about 3× because T1 decay scales with T. XY4/XY8
  sit on the T1 floor in both windows: at 0.7 µs, 3.57/3.50/3.47·10⁻³ at n = 4/8/16 against
  the 3.42·10⁻³ floor.
* CMA-ES does not beat the selected canonical sequence at 0.7 µs: the ratio is 0.996
  [0.993, 1.000] at n = 4 and 0.999 [0.998, 1.001] at n = 8.
* CPMG and UDD get *worse* as n grows (14.0·10⁻³ at n = 16). Their Y-only pulses accumulate
  the 0.5 % amplitude error for input states off the Y axis. XY-type phase cycling cancels it.
* Hahn (one pulse) reaches 3.97·10⁻³, already within 16 % of the floor.

### W3. 1/f flux-noise sweep (`willow_one_over_f_…`)

![1/f](../figures/fig_willow_onef.png)

**Fig. W3.** Held-out infidelity at T = 0.7 µs vs 1/f amplitude, in multiples of the
Willow-calibrated A (dotted vertical line at 1). The lines are free evolution, Hahn, and n = 8
CPMG/XY4/XY8/CMA-ES; the green squares are XY8 at n = 16. The XY4 (n = 8) line is hidden under
XY8 because they are equal to within 0.1 %. The dashed line is the T1 floor.

**What it shows:**

* At the Willow-calibrated amplitude, free evolution loses 13.2·10⁻³, about 4× the T1 floor,
  while any XY sequence removes almost all of the 1/f contribution.
* Even at 30× the calibrated noise, XY8 at n = 16 stays within 1.5·10⁻³ of the floor
  (4.87·10⁻³).
* CMA-ES at equal n is at best marginally better: ratio 0.98 [0.96, 1.00] at n = 8, ×30, and
  0.89 [0.85, 0.94] at n = 4, ×30. A ratio below 1 means CMA-ES is worse than the selected
  baseline.
* Conclusion: for single-qubit 1/f dephasing, canonical DD is enough on this timescale.
* The flat CPMG line is the amplitude-error effect from Fig. W2, not dephasing.

### W4. Residual ZZ × ancilla state × measurement-induced transitions (`willow_zz_…`)

![zz](../figures/fig_willow_zz.png)

**Fig. W4.** Held-out infidelity at T = 0.7 µs vs residual ZZ ξ/2π, which runs from 0 to
1 MHz (tunable couplers are typically nulled to roughly 0–100 kHz; 1 MHz is a stress case).
There is one panel per ancilla preparation. Grey shows free evolution and orange the best
canonical sequence at n = 8. Solid lines have measurement-induced ancilla transitions (MIT)
off; dashed lines have MIT on. Pink diamonds are CMA-ES (n = 8) at the four pre-selected MIT-on
points. The dotted line is the T1 floor.

**What it shows:**

* **A in |0⟩:** ZZ does nothing unless MIT excites A, which happens for free evolution at
  ≥ 300 kHz.
* **A in |1⟩ or |+⟩:** without DD the error explodes (0.25 at 300 kHz with A in |1⟩), because
  ZZ is a large *static* frequency shift. Every DD sequence echoes it: the best canonical stays
  at 3.5–3.7·10⁻³ up to 1 MHz with MIT off.
* Only when A *jumps* during the window (MIT on) at strong ZZ does a residual remain, which is
  5.3·10⁻³ at 1 MHz with A in |1⟩.
* **Even there CMA-ES does not help:** n = 8 ratio 0.92 [0.90, 0.94] for A in |1⟩ and 0.96
  [0.94, 0.98] for A in |+⟩ at 1 MHz; 1.00 [1.00, 1.00] at 300 kHz.
* Reason: a jump happens at a random time, so no fixed schedule can be tailored to it.

### W5. Readout-crosstalk measurement-induced dephasing sweep (`willow_mid_…`)

![mid](../figures/fig_willow_mid.png)

**Fig. W5.**

* **Left:** held-out infidelity at T = 0.7 µs vs the steady-state crosstalk dephasing rate
  Γ_m, from 0 to 10⁶ s⁻¹. That spans n̄ = 0 to 1.1 crosstalk photons and an ac-Stark shift of
  0 to 663 kHz for our χ and κ. The lines are free evolution, Hahn, and the best canonical
  sequence at n = 4/8/16; the diamonds are CMA-ES at n = 4/8.
* **Right:** held-out ratio ε_best-canonical/ε_CMA-ES with 95 % CIs. Values above 1 mean the
  optimizer helps.

**What it shows:**

* This is the one noise source where DD is clearly *not* at the T1 floor: its correlation time
  (64 ns) is comparable to the pulse spacing. The best canonical sequence at n = 8 rises from
  3.50·10⁻³ (Γ_m = 0) to 6.36·10⁻³ (10⁵ s⁻¹) and 31.9·10⁻³ (10⁶ s⁻¹).
* The largest gain comes from **more pulses**, not optimization: n = 16 XY4 reaches
  4.56·10⁻³ at 10⁵ s⁻¹ and 14.6·10⁻³ at 10⁶ s⁻¹.
* At equal n, CMA-ES beats the canonical sequence only at the strongest crosstalk: ratio 1.10
  [1.02, 1.18] at n = 4 and 1.03 [1.01, 1.06] at n = 8, at Γ_m = 10⁶ s⁻¹.
* At Γ_m ≤ 3·10⁵ s⁻¹ every interval includes or falls below 1. At n = 8 and Γ_m = 10⁵ s⁻¹ the
  ratio is 0.96 [0.93, 0.99], so CMA-ES is *worse*, which suggests overfitting to the training
  draws.
* We have one training run per point, with an 800-evaluation budget. **Treat the 10⁶ s⁻¹ gains
  as exploratory.** They were seen in 2 of the 12 optimized cells in this sweep.

### W6. Predicted signal of the proposed MID hardware experiment (`willow_mid_hw_…`)

![mid hw](../figures/fig_willow_mid_hw_prediction.png)

**Fig. W6.** These are simulation predictions for the protocol in
[`MID_EXPERIMENT_PROTOCOL.md`](MID_EXPERIMENT_PROTOCOL.md): D in |+x⟩, the readout pulse on A of
length τ starting at t = 0, and the arm (Ramsey / Hahn echo / XY4 / CPMG-8) running during it.

* **Left:** fringe amplitude of D, the length of D's equatorial Bloch vector, which is what a
  phase-swept final π/2 pulse measures. It is plotted vs τ for Γ_m = 0 (solid), 10⁵ (dashed) and
  10⁶ s⁻¹ (dotted).
* **Right:** Ramsey phase of D vs τ, which is the integrated ac-Stark shift.

**How to read it:**

* At τ = 700 ns and Γ_m = 10⁵ s⁻¹, the Ramsey amplitude drops from 0.963 to 0.912. That drop
  of 0.05 is resolvable with about 10⁴ shots per point. The phase moves by 0.26 rad.
* Echo and DD recover part of the lost amplitude (XY4 0.973, CPMG-8 0.980), because the slow
  Stark part is refocused. The remainder is the fast shot noise.
* Comparing Ramsey, echo and DD on hardware therefore separates the deterministic Stark shift
  from stochastic photon dephasing. It also tells us directly whether Γ_m on a real tunable
  device is in the range (≳ 3·10⁵ s⁻¹) where optimized DD could matter.
* CPMG-8 starts below XY4 at Γ_m = 0 (0.987 vs 0.994). This is again the amplitude-error
  effect on a |+x⟩ input with Y pulses.

### W7. Proposed hardware circuit

![mid circuit](../figures/fig_willow_mid_experiment_circuit.png)

**Fig. W7.** The pulse/gate circuit Gilad asked for; full description in
[`MID_EXPERIMENT_PROTOCOL.md`](MID_EXPERIMENT_PROTOCOL.md).


## 3b. The same sweeps in the original 2 µs window

Every sweep above was rerun unchanged except for the window: **T = 2 µs**, our original
window, with the same Willow device, 24 ns pulses, seeds and budgets. Command:
`python scripts/run_willow.py --exp <name> --T 2e-6`. Fig. W2 already compares the two windows
for 1/f + T1 alone.

* The **T1 floor** is 9.70·10⁻³ at 2 µs, against 3.42·10⁻³ at 0.7 µs.
* The readout tone, ZZ and photon noise act for the whole 2 µs. Read this as "DD during a 2 µs
  measurement/idle window", not a model of a 500 ns Willow readout.

![circuit 2us](../figures/fig_willow_circuit_sim_T2us.png)

**Fig. W1′.** Same circuit as Fig. W1 with T = 2 µs. The XY8 (n = 8) pulses are now
250 ns apart.

![1/f 2us](../figures/fig_willow_onef_T2us.png)

**Fig. W3′ — 1/f sweep, 2 µs.**
* At the calibrated amplitude, free evolution is 76.1·10⁻³, while XY8 at n = 8 reaches
  10.34·10⁻³ and n = 16 (XY4) reaches 10.03·10⁻³, 3 % above the floor.
* The longer window exposes more low-frequency noise: at ×30, n = 16 XY8 is 19.6·10⁻³, twice
  the floor (vs 1.4× at 0.7 µs).
* CMA-ES is never better than the selected canonical sequence: ratios 0.97–1.00, with the
  upper CI at most 1.013.

![zz 2us](../figures/fig_willow_zz_T2us.png)

**Fig. W4′ — ZZ sweep, 2 µs.**
* Without DD, a static ZZ with the ancilla in |1⟩ produces a large error (0.54 at 300 kHz). It
  drops again at 1 MHz only because 2π·1 MHz·2 µs = 4π is a full number of turns. That is a
  coincidence of the static phase and disappears with any jitter.
* With MIT off, n = 8 XY8 stays within 3.3·10⁻³ of the floor up to 1 MHz (12.97·10⁻³).
* Ancilla jumps (MIT on) hurt much more in the longer window, because there is more time for a
  jump: 33.8·10⁻³ at 1 MHz with A in |1⟩.
* CMA-ES is worse than the canonical sequence at every optimized point (ratios 0.84–1.01; at
  1 MHz with A in |+⟩: 0.84 [0.77, 0.90] at n = 8).

![mid 2us](../figures/fig_willow_mid_T2us.png)

**Fig. W5′ — readout-crosstalk sweep, 2 µs.**
* Photon noise acting for 2 µs dominates quickly: n = 8 reaches 40.0·10⁻³ at Γ_m = 10⁵ s⁻¹
  (6.4·10⁻³ at 0.7 µs). More pulses again help most: n = 16 gives 24.4·10⁻³.
* At Γ_m = 10⁶ s⁻¹ every arm is heavily dephased, and free evolution even appears better than
  at 3·10⁵ s⁻¹ because the large Stark phase wraps.
* **In the 2 µs window CMA-ES gives no significant gain anywhere.** Its largest ratio is 1.03
  [0.98, 1.09] (n = 4, 10⁶ s⁻¹), and 10 of 12 ratios are below 1.

![mid hw 2us](../figures/fig_willow_mid_hw_prediction_T2us.png)

**Fig. W6′ — predicted hardware signal with readout lengths up to 2 µs.**
* With the readout on for τ = 2 µs at Γ_m = 10⁵ s⁻¹, the Ramsey fringe amplitude drops from
  0.784 to 0.664, while echo gives 0.815, XY4 0.864 and CPMG-8 0.889.
* Longer readout pulses give a larger and easier-to-measure dephasing signal. Running them
  alongside the 0.7 µs points also checks that the decay scales linearly with τ.

**0.7 µs vs 2 µs in one line:** the longer window makes every noise source matter more, and
makes CMA-ES look *worse* relative to XY4/XY8, not better. The only exploratory gains (0.7 µs,
Γ_m = 10⁶ s⁻¹) do not reappear at 2 µs.

## 4. Pinned runs (all `git.dirty = false`)

| Experiment | Run directory |
|---|---|
| window | `results/willow_window_20261213T231917Z_5768392eae1b` |
| 1/f | `results/willow_one_over_f_20261213T231942Z_21d6b23c1cba` |
| ZZ | `results/willow_zz_20261213T232105Z_eca01d94755e` |
| MID sweep | `results/willow_mid_20261213T232009Z_926e3a8cfa5d` |
| MID hardware prediction | `results/willow_mid_hw_20261213T232155Z_fe0c9bddda45` |
| 1/f, 2 µs | `results/willow_one_over_f_T2us_20261213T234141Z_6acfb158a6fd` |
| ZZ, 2 µs | `results/willow_zz_T2us_20261213T234324Z_485c1726378b` |
| MID sweep, 2 µs | `results/willow_mid_T2us_20261213T234406Z_0ccc03a07ee7` |
| MID hardware prediction, 2 µs | `results/willow_mid_hw_T2us_20261213T234416Z_b89f71634b33` |

Verify with `python -m ddopt.provenance verify results/willow_*`.

## 5. Limitations

* One training run and one optimizer seed per optimized cell, with 800 evaluations. The older
  pre-registered study used 3 runs and 2000 evaluations, so optimizer results here are
  exploratory.
* All crosstalk, ZZ, MIT and control-error values are assumptions chosen to bracket plausible
  ranges. None is a measurement.
* Simplifications in the measurement model:
  * Readout is dispersive only, and the ancilla projection at t = 0 is instantaneous.
  * The resonator does not re-ring after an ancilla jump.
  * The photon-noise amplitude scales as √n̄(t) during ring-up.
  * The Stark shift is not frame-corrected.
* Square pulses and a classical-noise model; no leakage.
