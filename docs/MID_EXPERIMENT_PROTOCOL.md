# Experiment proposal: measurement-induced dephasing of a data qubit during a neighbor's readout

**Status: PROPOSAL — NOT RUN.** Written for Gilad Sivan (Quantum Machines), who offered to run
a measurement-induced-dephasing experiment on hardware he has access to. Nothing here has been
executed, and no device values are assumed known. The predicted curves (Fig. W6) come from our
model with assumed parameters. All element and operation names in the QUA sketch are
placeholders. The project's hardware gates still apply (`docs/HARDWARE_PROTOCOL.md`): the
experiment runs only on Gilad's side, under his lab's authorization.

## Question

While qubit A (the "ancilla") is being read out, how much extra dephasing does a neighboring
qubit D (the "data" qubit) suffer, and of what kind? We want to separate four effects:

| Effect | Signature on D | How the protocol separates it |
|---|---|---|
| ac-Stark shift from readout photons reaching D (crosstalk) | deterministic phase ∝ amplitude² × τ | Ramsey **phase** vs readout amplitude a and length τ; refocused by echo |
| photon shot-noise dephasing (Γ_m = 8χ²n̄/κ) | extra **amplitude** decay ∝ a² × τ, *not* refocused by echo when 2/κ ≲ pulse spacing | Ramsey vs echo vs XY4/CPMG amplitude |
| residual ZZ to A | phase difference ξτ between A = \|0⟩ and A = \|1⟩ preparations | A-state arm |
| measurement-induced transitions of A (MIT) | ZZ phase that becomes random for some shots | post-select on A's outcome; compare with A's prepared state |

## Circuit (Fig. W7, `figures/fig_willow_mid_experiment_circuit.png`)

![circuit](../figures/fig_willow_mid_experiment_circuit.png)

Per shot:

1. **Reset** A and D: active reset, or wait ≥ 5·T1.
2. **Prepare A** in |0⟩ (identity) or |1⟩ (X180 on A). This is the ZZ / state-dependence arm.
3. **Prepare D** in |+x⟩ with Y90 on D, finishing just before t = 0.
4. **t = 0:** start `measure()` on A: a readout pulse of amplitude *a* and length τ on A's
   resonator, *with* demodulation/acquisition, so measurement back-action on A is real.
   **During [0, τ]**, D runs one *arm* (equal τ in all arms, D pulse starts on the 4 ns grid):
   * **R** Ramsey: nothing.
   * **E** Hahn echo: Y180 at τ/2.
   * **X4** XY4: X Y X Y π pulses at CPMG positions τ(k − ½)/4.
   * **C8** CPMG-8: eight Y180 at τ(k − ½)/8.
   * **O** optional: an optimized schedule we provide from simulation.
5. **Wait t_dep** for A's resonator to deplete, so that leftover photons do not dephase D during
   the final pulse. Choose t_dep ≈ 5/κ_A or use an active depletion pulse. Use the same t_dep in
   all arms and in the a = 0 reference. If DD is kept running during t_dep, state that clearly.
6. **Analysis pulse on D:** X90 with phase φ swept over 8–16 values in [0, 2π). Then measure D.
7. **Record A's outcome** from step 4.

**Sweeps** (fully interleaved/randomized order to average over drift; Gate 5 in
`HARDWARE_PROTOCOL.md`):

* readout amplitude a ∈ {0, 0.25, 0.5, 0.75, 1.0, 1.2} × a_cal, where a_cal is the calibrated
  readout amplitude;
* τ ∈ {200, 300, 500, 700, 1000} ns, which includes the 500 ns and 700 ns operating points.
  Optionally add 1500 and 2000 ns: the signal is larger there (see the table below), and the
  extra points check that the decay scales linearly with τ;
* arm ∈ {R, E, X4, C8 (, O)};
* A prep ∈ {|0⟩, |1⟩}.

That is 6 × 5 × 4 × 2 = 240 settings × ~12 phases. At ~2·10³ shots each, this is ~5.8·10⁶
shots. Start with a = {0, a_cal}, τ = {500, 700} ns and arms R/E/X4 (24 settings) if time is
short.

**Controls:**

* (i) a = 0: the intrinsic decay of each arm (1/f, T1, pulse errors).
* (ii) The same readout pulse **detuned by several κ** from A's resonator, so it puts few photons
  in the resonator. Any remaining effect on D is direct drive/line crosstalk, not photons.
* (iii) A prep |0⟩ vs |1⟩ at a = 0 measures static ZZ (ξ = Δphase/τ, to be compared with the
  Ramsey arm).
* (iv) A Ramsey on A itself with the same readout pulse (optional) calibrates n̄ of A's own
  resonator.

## Analysis

For each setting, fit P(D = 0 | φ) = ½[1 + C·cos(φ − θ)]:

* **Fringe amplitude C(a, τ, arm, A).** Normalize by the a = 0 value of the same arm:
  C_rel = C/C(a=0), and fit C_rel = exp(−Γ_m(a)·τ_eff). Expect Γ_m ∝ a² (∝ n̄) in the dispersive
  regime. The echo/DD-to-Ramsey ratio of Γ_m tells how much of the photon noise is slow enough
  to be refocused.
* **Phase θ(a, τ).** Ramsey slope dθ/dτ = δ_Stark(a) + ξ·P(A=1). The combination Γ_m/δ_Stark =
  4χ/κ is a model consistency check that needs no n̄ calibration.
* **Post-selection.** Compare shots where A's outcome equals its prepared state with shots
  where it does not. The difference isolates MIT/T1 events of A during readout.
* Uncertainty: bootstrap over shots, and over repeated interleaved blocks for drift.

## What our simulation predicts (Fig. W6)

With assumed χ/2π = 0.3 MHz and κ/2π = 5 MHz, Willow-calibrated 1/f, T1 = 68 µs and 24 ns
pulses, at τ = 700 ns:

| Γ_m (s⁻¹) | n̄ | Stark/2π | Ramsey C | Echo C | XY4 C | CPMG-8 C | Ramsey phase |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 0.963 | 0.993 | 0.994 | 0.987 | 0.00 rad |
| 10⁵ | 0.11 | 66 kHz | 0.912 | 0.953 | 0.973 | 0.980 | 0.26 rad |
| 3·10⁵ | 0.33 | 199 kHz | 0.817 | 0.878 | 0.933 | 0.965 | 0.78 rad |
| 10⁶ | 1.1 | 663 kHz | 0.561 | 0.658 | 0.802 | 0.909 | 2.58 rad |

(Run `willow_mid_hw_20261213T232155Z_fe0c9bddda45`; a single seed of 1024 trajectories, so the
values carry Monte-Carlo error of about ±0.003.)

With longer readout pulses (optional τ = 2000 ns, run
`willow_mid_hw_T2us_20261213T234416Z_b89f71634b33`), the fringe amplitudes are:

| Γ_m (s⁻¹) | Ramsey C | Echo C | XY4 C | CPMG-8 C |
|---|---|---|---|---|
| 0 | 0.784 | 0.973 | 0.982 | 0.976 |
| 10⁵ | 0.664 | 0.815 | 0.864 | 0.889 |
| 3·10⁵ | 0.476 | 0.569 | 0.665 | 0.738 |

At 2 µs the Ramsey amplitude is already reduced by intrinsic 1/f dephasing (0.784 at Γ_m = 0).
The echo arms are the cleaner probe of Γ_m at long τ.

**Decision rule for our project:** if the measured Γ_m at the operating readout amplitude is
≲ 10⁵ s⁻¹, n = 16 XY4/XY8 already brings D close to its T1 floor in simulation (Fig. W5), and
optimized DD has no room to help. If it is ≳ 3·10⁵ s⁻¹, measurement-specific optimization is
worth testing on hardware.

## QUA sketch (placeholder names, NOT HARDWARE TESTED)

```python
# NOT HARDWARE TESTED. Elements: "qA", "qD" (xy drive), "rrA", "rrD" (readout); operations
# "x180", "y180", "x90", "y90", "readout" must exist in the lab's calibrated config.
from qm.qua import *

with program() as mid_exp:
    n = declare(int); a = declare(fixed); tau = declare(int); ph = declare(fixed)
    I = declare(fixed); Q = declare(fixed); IA = declare(fixed); QA = declare(fixed)
    stI = declare_stream(); stA = declare_stream()
    with for_(n, 0, n < N_SHOTS, n + 1):
        with for_each_((a, tau), (AMPS, TAUS_CYCLES)):           # tau in 4 ns cycles
            with for_each_(ph, PHASES):                            # turns, 0..1
                # 1-2 reset + A preparation (arm A=|1> adds play("x180", "qA"))
                wait(RESET_CYCLES, "qA", "qD")
                play("y90", "qD")                                  # 3: D -> |+x>
                align("qD", "rrA")
                # 4: readout on A for tau cycles, DD on D in parallel (XY4 shown)
                measure("readout" * amp(a), "rrA", None,
                        dual_demod.full("cos", "sin", IA))          # length set via tau-specific op
                wait(tau // 8 - X180_CYC // 2, "qD")
                play("x180", "qD"); wait(tau // 4 - X180_CYC, "qD")
                play("y180", "qD"); wait(tau // 4 - X180_CYC, "qD")
                play("x180", "qD"); wait(tau // 4 - X180_CYC, "qD")
                play("y180", "qD"); wait(tau // 8 - X180_CYC // 2, "qD")
                wait(T_DEP_CYCLES, "qD")                           # 5: ringdown
                frame_rotation_2pi(ph, "qD"); play("x90", "qD")     # 6: phase-swept analysis
                reset_frame("qD")
                align("qD", "rrD")
                measure("readout", "rrD", None, dual_demod.full("cos", "sin", I))
                save(I, stI); save(IA, stA)                         # 7
```

The sketch shows the structure only. Gilad's lab config decides how the readout length τ is
varied (a per-τ operation or `duration=`) and how timing is aligned. The QUA wait/play
durations are in 4 ns clock cycles, so `wait` must be verified in the QM simulator before any
run (vendor caveat; see `HARDWARE_PROTOCOL.md` §1).

## What we need back (if run)

Raw or averaged P(D=0 | φ) per setting with shot counts, A's outcomes, calibration snapshot
(T1, T2*, T2E of D; κ, χ of both resonators if known; ZZ at idle coupler bias), pulse widths,
and the readout amplitude a_cal. We will fit Γ_m(a) and δ_Stark(a) with
`ddopt.measurement` conventions, and feed them back into the simulation instead of the
assumed values.
