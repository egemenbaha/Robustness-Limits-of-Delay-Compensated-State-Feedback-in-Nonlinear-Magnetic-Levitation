# Robustness Limits of Delay-Compensated State Feedback in Nonlinear Magnetic Levitation

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/egemenbaha/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/blob/main/colab/01_MaglevLab.ipynb)  
Reproduce the 57,330-case stability sweep on a CPU. [Notebook and validation](colab/)

**How much feedback delay can a suspended steel sphere tolerate?** Maglev Lab simulates the sphere at a sampling rate of 1 kHz. A single extra sample of delay can destabilize the nominal regulator. The interactive experiment shows how that change affects the motion of the sphere.

[**Open the experiment**](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/) · [Read the paper (PDF, 15 pages)](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/paper/MaglevLab.pdf?v=3) · [LaTeX source](paper/) · [Numerical verification](https://github.com/egemenbaha/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/actions/workflows/verify.yml)

![The gap oscillates with delayed state feedback. Replaying the applied voltages lets the same gain recover the 10 mm target.](paper/response.svg)

## Robustness under uncertainty

**A locally stable sphere can settle at the wrong gap.** At 6 ms the predictor stabilizes every one of 2,205 linearizations in a ±10% parameter grid. Only 160 equilibria meet the ±0.05 mm tolerance. The [analytic derivation and stability maps](verification/stability.md) explain why resistance and mass move the target while base inductance affects the dynamics.

In 12,000 independent simulated releases, both full-state controllers receive the same sensor errors, delays and drive limits. With the nominal gain fixed, replay changes the settling rate by **−1.75 percentage points at 1–5 ms** and **+6.05 points at 6–12 ms**. This depends on the specified distribution of plant and sensor errors.

[Explore the four position-only controllers](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/?v=3#study) · [Study protocol and CSV export](verification/robustness.md) · [Numerical summary](verification/summary.json)

The position-only experiment evaluates PID, observer LQR, LQG and MPC with 216 configurations per family and a separate tuning set. Switch between the two tuning objectives to see how more frequent settling can coincide with more exits from the model range. These are simulation results. No hardware experiment was performed.

## Try the experiment

1. Set the delay to **5 ms** and press play. The sphere starts 1 mm below its target. The gap enters the settling band for the last time at 192 ms.
2. Change the delay to **6 ms**. Look at the local stability plot. The largest pole magnitude has crossed one.
3. Switch the apparatus to **Predictor**. The controller advances the delayed state using the applied voltages. Inspect the voltage trace and export the samples to CSV.

The apparatus is schematic. The browser computes all four responses locally and replays the motion at one tenth speed. Click the legend to show or hide curves. The selected controller determines the sphere motion, cursor and readout.

## Nominal release

Simulated 50 g sphere, 10 mm target, 11 mm initial gap, 1 A initial current, 0–12 V drive, no sensor noise. The controller holds each voltage for 1 ms. The nonlinear model is integrated with a 0.25 ms step.

| Controller | Delay | Settling time | RMS gap error | Coil heat |
| --- | ---: | ---: | ---: | ---: |
| LQR | 0 ms | 67 ms | 0.216 mm | 3.043 J |
| LQR | 5 ms | 192 ms | 0.216 mm | 3.027 J |
| LQR | 6 ms | Unsettled | 0.546 mm | 2.821 J |
| LQR with state prediction | 6 ms | 75 ms | 0.265 mm | 3.056 J |
| Position PID | 6 ms | Unsettled | 0.595 mm | 3.158 J |

Settling requires a final interval of at least 50 ms within 0.05 mm of the target over a 500 ms run. With a fixed 6 V, the gap exits the model domain at 79.50 ms. The 5 to 6 ms transition applies to this specific gain, sample rate and linearization.

The two LQR variants receive delayed position, velocity and current. PID uses position alone. With noise enabled, only the position reading is perturbed. The lab uses the same seed for all controllers. An [offline comparison using a single position sensor](verification/estimated_mpc.md) combines Kalman filtering, delay compensation and constrained model predictive control. At 6 ms and 25 µm noise, clipped LQR with the same state estimate matched the applied MPC commands within 10⁻⁹ V. Changing only the PID gains raised the settling count from 0 to 93 of the 100 paired cases.

## Mechanics and circuit

The downward air gap is $x$, the coil current is $i$ and the applied voltage is $u$. A common inductance law links the force and the circuit.

$$
m\ddot{x}=mg-k(i/x)^2, \qquad u=Ri+\frac{d}{dt}[L(x)i], \qquad L(x)=L_0+2k/x.
$$

The [simulation engine](engine.js) uses current as a state. The [independent calculation](verification/reference.py) uses flux linkage and integrates the nonlinear equations with DOP853. The [design script](verification/design.py) solves the discrete Riccati equation and checks all 31 delay matrices.

A [sensitivity check](verification/check.py) leaves the predictor and its 6 V bias unchanged while increasing only the plant resistance by 1%. At 6 ms delay the gap reaches 10.0574 mm at 500 ms. This agrees with the shifted equilibrium and exceeds the 0.05 mm error tolerance.

### What can the measurements establish?

The [force balance study](verification/experiment.md) uses two published bench recordings from [Guerrero and colleagues](https://doi.org/10.1109/TLA.2026.11488418). At the recorded sensor scales, the two runs yield disjoint ranges of the force coefficient needed for balance. The sign of the discrepancy depends on the assumed coefficient. The data concern a separate physical apparatus. They cannot establish that the simulated controllers would work on that apparatus.

## Reproduce the study

Open `index.html` directly in a modern browser. No installation or external service is needed. For the computational checks, use Node.js 22 or newer and Python 3.13. The robustness experiment also requires a C++17 compiler on Linux or macOS.

```sh
git clone https://github.com/egemenbaha/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation.git
cd Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation
node --test
node verification/figures.js
node verification/preview.js
node verification/sensitivity.js
git diff --exit-code -- paper/curves.tex paper/response.svg paper/sensitivity.tex

python3.13 -m venv .venv
.venv/bin/python -m pip install -r verification/requirements.txt
.venv/bin/python verification/check.py
.venv/bin/python verification/estimated_mpc.py --trials 100
.venv/bin/python verification/stability_map.py
.venv/bin/python verification/crosscheck.py
.venv/bin/python verification/robustness.py
```

The [noise sweep](verification/sensitivity.js) uses 100 paired seeds, three controllers and four levels. The estimated MPC script runs a separate experiment. CI uses ten seeds for that longer check. The [recording instructions](verification/experiment.md) describe how to run the empirical test with the authors' original files. The raw recordings are excluded.

The [paper directory](paper/) includes the compiled PDF, all seven LaTeX files and compilation instructions.
