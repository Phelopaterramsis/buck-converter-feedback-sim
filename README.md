# Feedback Control of a 36 V → 12 V Buck Converter

**EEE5317C Power Electronics I · University of Florida · Fall 2026 · Phelopater Ramsis**

[![Open the simulator](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://buck-converter-feedback-sim.streamlit.app)

**Live simulator:** [buck-converter-feedback-sim.streamlit.app](https://buck-converter-feedback-sim.streamlit.app). It runs in the browser with nothing to install. If nobody has used it for a while, it first shows a *wake up* button and starts in about 30 s.

**Report:** [Project_Buck_Feedback_Design.pdf](report/Project_Buck_Feedback_Design.pdf) (17 pages). Page 1 is a clickable table of contents: Steps 1–8 are on pp. 2–14, the **Bonus Point (f_c ≥ 1 kHz) on p. 15**, the requirements check and design summary on p. 16, and the simulator (additional work, not required) on p. 17.

## About the project

The task is to design voltage-mode feedback control for a buck converter. First the voltage sensor is chosen; then a PID compensator is designed with the highest practical crossover frequency and a phase margin of at least 30°. The compensator is then realized as a Type-III op-amp circuit and checked with time-domain simulations of line and load steps.

The simulator was built as additional work. It opens with the project values. You can change any component, compensator or operating point, or switch the feedback loop off, and every Bode plot, transient and margin updates.

![The simulator at start-up](docs/screenshots/overview.png)

## Results

**Specifications:** V_g = 36 V (line step 48 → 60 V), V = 12 V ± 1 %, L = 100 µH, C = 47 µF with ESR R_O = 20 mΩ, R = 3 Ω (4 A), f_s = 140 kHz, V_M = 1 V, V_ref = 5 V.

| Step | Result |
|---|---|
| 1. Steady state | D = 0.333, Δi_L = 0.286 A (peak ripple), CCM, output ripple 14 mV p-p |
| 2. Plant | G_d0 = 36 V, f₀ = 2.31 kHz, Q = 2.01, ESR zero f_z = 169 kHz |
| 3. Uncompensated loop | T_u0 = 15 (23.5 dB); f_c = 9.2 kHz with only 10.7° of phase margin |
| 4. Sensor and compensator | H = 5/12; f_c = f_s/4 = 35 kHz, chosen from a sweep measured on the switching model; PID with G_cm = 3.92, f_L = 3.5 kHz, lead zero/pole 9.00 / 136.2 kHz |
| 5. Compensated loop | 34.3 kHz / 55.8° phase margin (averaged model); 27.8 kHz / 49.9° measured on the switching model; \|T(120 Hz)\| = 65 dB |
| 6. Op-amp circuit (Type III) | R1 = 10.0 kΩ, R2 = 40.2 kΩ, R3 = 698 Ω, C1 = 1.1 nF, C2 = 27 pF, C3 = 1.6 nF |
| 7. Complete circuit | Sensor + buffer, Type-III error amplifier, PWM comparator, gate driver |
| 8. Transients | Line step 48 → 60 V: peak 12.032 V. Load step 4 → 3 A: peak 12.089 V. Both stay within ±1 % |
| **Bonus point** (f_c ≥ 1 kHz) | **Met.** The lowest crossover in any case is 27.8 kHz, and the phase margin is at least 44.2° (≥ 30° required) |

| Load step 4 → 3 A | Feedback ON vs OFF |
|---|---|
| ![](docs/screenshots/load_step.png) | ![](docs/screenshots/feedback_on_off.png) |

## Things to try in the simulator

1. **Turn the feedback loop off,** then run a line step. The output goes to D·V_g = 15 V and rings. Turn the loop back on and it stays at 12 V.
2. **Set the compensator to G_c = K.** The loop rings strongly (10.7° of phase margin) and settles at 11.25 V instead of 12 V, because there is no integrator.
3. **Switch off the capacitor ESR.** The phase margin drops by about 11°.
4. **Set V_g = 60 V.** The crossover rises to 54 kHz, while the phase margin barely changes.
5. **Auto-design the PID for f_c = 60 kHz,** then press *Run measurement*. The switching model crosses over at about 41 kHz, lower than the averaged model predicts.
6. **Set R = 60 Ω.** The converter enters DCM and still regulates 12 V.

![Loop gain measured on the switching model](docs/screenshots/loop_gain_measurement.png)

---

Reference: R. W. Erickson and D. Maksimović, *Fundamentals of Power Electronics*, 2nd ed., Springer, 2001. · License: [MIT](LICENSE)
