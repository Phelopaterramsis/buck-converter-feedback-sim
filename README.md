# Feedback Control of a 36 V → 12 V Buck Converter

**EEE5317C Power Electronics I · University of Florida · Fall 2026 · Phelopater Ramsis**

[![Open the simulator](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://buck-converter-feedback-sim.streamlit.app)
[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/Phelopaterramsis/buck-converter-feedback-sim?quickstart=1)
[![tests](https://github.com/Phelopaterramsis/buck-converter-feedback-sim/actions/workflows/tests.yml/badge.svg)](https://github.com/Phelopaterramsis/buck-converter-feedback-sim/actions/workflows/tests.yml)

This repository holds the complete course project:

- the **design report**: Steps 1–8, the **bonus point** (f_c ≥ 1 kHz), and a short section on the simulator (additional work, not required);
- the **Python analysis** that produced every number and figure in the report;
- an **interactive simulator** of the closed-loop converter that runs in a web browser.

The task is to design voltage-mode feedback control for a buck converter: pick the voltage sensor, then design a PID compensator with the highest practical crossover frequency and a phase margin of at least 30°. The compensator is then built as an op-amp circuit and checked with time-domain simulations.

---

## Start here

| | |
|---|---|
| **1. Read the report** | [**Project_Buck_Feedback_Design.pdf**](report/Project_Buck_Feedback_Design.pdf) (17 pages). Page 1 is a clickable table of contents: Steps 1–8 on pp. 2–14, **Bonus Point (f_c ≥ 1 kHz) on p. 15**, requirements check and design summary on p. 16, and the simulator (additional work) on p. 17. |
| **2. Try the simulator, no installation** | [**buck-converter-feedback-sim.streamlit.app**](https://buck-converter-feedback-sim.streamlit.app). It opens with the project values; change any value or switch the feedback loop off and every plot updates. If nobody has used it for a while it first shows a *wake up* button and starts in about 30 s. |
| **2b. Or run it on GitHub** | [**Open in GitHub Codespaces**](https://codespaces.new/Phelopaterramsis/buck-converter-feedback-sim?quickstart=1). This starts the same app in a cloud workspace under your GitHub account; after 1–2 minutes the simulator opens in a preview tab. |
| **3. Check the numbers** | 16 automated tests compare the models and the app with the values in the report. They run on every push; see the [**tests**](https://github.com/Phelopaterramsis/buck-converter-feedback-sim/actions/workflows/tests.yml) badge above. |

![The simulator at start-up](docs/screenshots/overview.png)

---

## The design in one page

**Specifications.** V_g = 36 V (line step 48 → 60 V), V = 12 V ± 1 %, L = 100 µH, C = 47 µF with ESR R_O = 20 mΩ, R = 3 Ω (4 A), f_s = 140 kHz, V_M = 1 V, V_ref = 5 V.

| Step | Result |
|---|---|
| 1. Steady state | D = 0.333, Δi_L = 0.286 A (peak), CCM (K = 9.33 > K_crit = 0.667), output ripple 14 mV p-p |
| 2. Plant | G_vd = V_g(1 + s/ω_z)/Δ(s): G_d0 = 36 V, f₀ = 2.31 kHz, Q = 2.01, ESR zero f_z = 169 kHz |
| 3. Uncompensated loop | T_u0 = HV_g/V_M = 15 (23.5 dB); f_c = 9.2 kHz with only 10.7° of phase margin; dc error 6.3 % |
| 4. Sensor and compensator | H = 5/12 (R_a = 14.0 kΩ, R_b = 10.0 kΩ, buffer). The maximum crossover f_c = f_s/4 = 35 kHz was chosen from a sweep **measured on the switching model**. PID: G_cm = 3.92, f_L = 3.5 kHz, lead zero/pole 9.00 / 136.2 kHz (θ = 61.2°), f_p2 = 140 kHz |
| 5. Compensated loop | Averaged model 34.3 kHz / 55.8° (36 V), 53.3 kHz / 54.9° (60 V). **Measured on the switching model: 27.8 kHz / 49.9° and 42.1 kHz / 44.2°.** \|T(120 Hz)\| = 65 dB |
| 6. Op-amp circuit (Type III) | R1 = 10.0 kΩ, R2 = 40.2 kΩ, R3 = 698 Ω, C1 = 1.1 nF, C2 = 27 pF, C3 = 1.6 nF; OPA1612 (40 MHz GBW) |
| 7. Complete circuit | Divider + buffer, Type-III error amplifier with V_ref, PWM comparator and gate driver (schematic in the report and in the app) |
| 8. Transients | Line step 48 → 60 V: peak 12.032 V, back within ±0.2 % in 36 µs. Load step 4 → 3 A: peak 12.089 V, back within ±0.2 % in 14 µs. Both stay within ±1 % |
| **Bonus point** (announced in class: f_c ≥ 1 kHz with all other requirements met) | **Met.** The lowest crossover in any case is 27.8 kHz (switching model, measured), 27.8× the threshold. The phase margin is at least 44.2° (≥ 30° required). Full evidence on p. 15 of the report |

| Load step 4 → 3 A, switching and averaged models | Feedback ON vs OFF: line-to-output transfer function |
|---|---|
| ![](docs/screenshots/load_step.png) | ![](docs/screenshots/feedback_on_off.png) |

---

## Things to try in the simulator

1. **Turn the feedback loop off** (sidebar), then run a *line step* in the *Transient simulation* tab. The output goes to D·V_g = 15 V and rings at f₀. Turn the loop back on and it stays at 12 V.
2. **Compensator → G_c = K.** The loop is stable but rings strongly (10.7° of phase margin), and with no integrator the output settles at 11.25 V instead of 12 V.
3. **Switch off the capacitor ESR.** The phase margin drops by about 11°, because the ESR zero no longer adds phase near crossover.
4. **Set V_g = 60 V.** The crossover rises to 54 kHz (T ∝ V_g), while the phase margin barely changes.
5. **Compensator → Auto-design PID with f_c = 60 kHz.** The app warns that the averaged model is optimistic above f_s/4. Press *Run measurement* in the *Loop-gain measurement* tab: the switching model crosses over at about 41 kHz with 40° of phase margin, not at the ≈ 65 kHz / 52° that the averaged model predicts.
6. **Set R = 60 Ω.** The converter enters DCM, and the loop still regulates 12 V with D = 0.279 = √(K/6).

![Loop gain measured on the switching model](docs/screenshots/loop_gain_measurement.png)

---

## Repository contents

```
report/
  Project_Buck_Feedback_Design.pdf    the report
  latex/                              LaTeX source (main file, circuits.tex, additional_work.tex) and figs/
analysis/                             scripts behind every number and figure in the report
  plant.py, design.py, final_design.py   Steps 1–6: steady state, transfer functions, PID design, components
  sim.py, measure_T.py, sweep_fc.py      switching model and loop-gain injection used for the f_c study
  sweep_final.py, figures.py, step8.py   Step 4.2 table, Bode plots (Steps 3, 5), transients (Step 8)
  bonus_point.py                         bonus-point figure (f_c ≥ 1 kHz threshold) and numbers
  bonus_numbers.py                       what-if numbers quoted under "Things to try" (uses buck_sim)
app.py                                Streamlit simulator: sidebar controls, metrics and 8 tabs
buck_sim/                             simulator package (no user-interface code)
  model.py          steady state, G_vd, G_vg, Z_o with ESR, loop gain, margins
  compensator.py    PID design procedure, Type-III realization, E96/E24 rounding, finite-GBW op amp
  simulate.py       switching model, averaged model, loop-gain injection, step metrics
tests/              test_model.py (report values), test_app.py (app smoke tests)
assets/             schematics shown in the app
.devcontainer/      configuration for GitHub Codespaces
.github/workflows/  runs the tests on every push
```

## Run it on your own computer

Requires **Python 3.10 or newer**.

```bash
git clone https://github.com/Phelopaterramsis/buck-converter-feedback-sim.git
cd buck-converter-feedback-sim
pip install -r requirements.txt
streamlit run app.py        # opens http://localhost:8501
pytest                      # 16 checks against the report
```

**In PyCharm:** use **File → Project from Version Control…** and paste the repository URL. Accept the virtual environment created from `requirements.txt`, then run `streamlit run app.py` in the **Terminal** tab.

## Reproduce the report

```bash
cd analysis
pip install -r requirements.txt
python figures.py && python step8.py && python bonus_point.py   # about 30 s; writes to report/latex/figs/
python sweep_final.py                                              # Step 4.2 sweep (slower)
cd ../report/latex
pdflatex Project_Buck_Feedback_Design.tex && pdflatex Project_Buck_Feedback_Design.tex
```

## How the models work

* **Small-signal model (Erickson Ch. 7–8).** G_vd = V_g (1 + s/ω_z)/Δ(s) and G_vg = D (1 + s/ω_z)/Δ(s), with Δ(s) = 1 + s/(Qω₀) + (s/ω₀)², ω₀ = 1/√(LC(1 + R_O/R)), Q = 1/(ω₀(L/R + R_O C)) and ω_z = 1/(R_O C).
* **Loop gain (Ch. 9).** T = G_c (1/V_M) G_vd H. The phase margin is 180° + ∠T(f_c), valid for a single crossover with no right-half-plane poles in T. The gain margin is taken only where ∠T = −180° and |T| < 1. If the phase dips below −180° where |T| > 1 (possible with a high PI zero), the app reports the loop as *conditionally stable* instead of showing a negative gain margin.
* **Type-III compensator.** G_c = Z_f/Z_i, where Z_i = R1 ∥ (R3 + 1/sC3) and Z_f = (R2 + 1/sC1) ∥ 1/sC2. The inversion of the op amp is the minus sign of the summing junction, so G_c enters T with a positive sign. A finite op-amp gain A(s) = ω_GBW/s gives G_c,real = (Z_f/Z_i)/(1 + (1 + Z_f/Z_i)/A).
* **Switching model.** In each switch state the circuit is linear: L, C with ESR, the load, and the op-amp network with V_ref. It is integrated exactly with the matrix exponential, and the turn-off instant (v_c = sawtooth) is found by bisection. If the inductor current reaches zero the diode blocks, so DCM is simulated as well.
* **Averaged model.** The same circuit with the switch replaced by d = v_c/V_M, limited to 0…1.
* **Loop-gain measurement.** A small sine v_z is injected between the sensor buffer and the compensator input, and T = −v̂_y/v̂_x is read at that frequency. Because the buffer's output impedance is zero, T_v = T exactly (Erickson Sec. 9.6).

## Reference

R. W. Erickson and D. Maksimović, *Fundamentals of Power Electronics*, 2nd ed., Springer, 2001.

## License

MIT, see [LICENSE](LICENSE).
