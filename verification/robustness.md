# Robustness experiment

[Read the paper](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/paper/MaglevLab.pdf?v=3) · [Explore the groups](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/#study) · [Numerical summary](summary.json) · [Local stability maps](stability.md)

A controller can stabilize a displaced equilibrium and still miss a position target. This experiment separates three outcomes. **Settling** requires every gap sample from 450 through 500 ms inclusive within 10 ± 0.05 mm. **Exit** means that the gap reaches or crosses either 1 or 20 mm at an integration substep. **RMS** measures the true gap error at all 501 sample times of a completed release. Exits count as failures and have no full-record RMS.

## Repeat the study

Use Python 3.13, the pinned [dependencies](requirements.txt) and a C++17 compiler on Linux or macOS. Run these commands from the repository root. The numerical kernel builds into a temporary directory and runs on the CPU. Set CXX to a compiler path if needed. No recordings or network access are required after dependency installation.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r verification/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python verification/stability_map.py
.venv/bin/python verification/crosscheck.py
.venv/bin/python verification/robustness.py --workers 4
```

By default each study checks the committed outputs. Pass `--write` to the map and Monte Carlo scripts separately to update them after a deliberate change. Review the prose in the paper before rebuilding. To obtain all per-scenario metrics, including failures, run

```sh
.venv/bin/python verification/robustness.py --csv results
.venv/bin/python verification/stability_map.py --csv results/grid.csv
```

The Monte Carlo command produces `primary.csv`, `secondary.csv` and `isolated.csv`. Within each CSV, rows are indexed by case and variant. Exit time 0 indicates completion. Settling time −1 indicates failure. Truncated traces have NaN for RMS, copper heat, peak current and final error. Counts of voltage bounds and changed MPC moves stop at exit. The KKT field gives the largest projected-gradient residual for the constrained solver. The primary export includes the two fixed-gain references and an LQG control case using the winning MPC parameters. The isolated export varies one plant quantity per block and also includes the fully nominal plant. Repeated variants of an input draw are paired observations.

## Sampling and leakage controls

The design uses one release at 11 mm, zero velocity and 1 A. Each simulated run lasts at most 500 ms with 1 ms zero-order holds, four RK4 substeps per hold and a 6 V bias until the first reading. Resistance, base inductance and mass vary independently and uniformly over 5.4–6.6 Ω, 36–44 mH and 45–55 g. All 13 integer delays from 0 to 12 ms are equally likely. The upper drive limit takes 8, 10 or 12 V with equal probability. Independent Gaussian position errors have standard deviation 25 µm. These ranges are a chosen stress test. They have no probabilistic interpretation for a specific device.

[robustness.py](robustness.py) uses NumPy PCG64 with SeedSequence entropy 20261227. Streams 0 and 1 were used for pilot work on the search space and scoring rule. Stream 2 supplies 1,024 tuning scenarios. Stream 3 supplies 12,000 fresh evaluation scenarios. Each stream has four children for plant parameters, delay, ceiling and measurement errors. Replaying a case requires the same count and stream. For example, from the verification directory, `scenarios(3, COUNT)[42]` returns the complete input row for evaluation case 42. A controller sees its own positions corrupted by the same error sequence as its competitors. Row generation precedes parallel execution.

The main design was fixed after the pilot. The secondary objective is an exploratory sensitivity analysis motivated by the main result. It selects from the same grids using the training outcomes only. Gains remain fixed across the test set. Counts are conditional on this split. Repeating tuning on fresh data would be needed to measure selection variability.

## Two comparisons

**Fixed feedback gain.** Delayed LQR and replay use the original K. Both receive exact delayed velocity and current in addition to noisy position. At zero delay the two implementations must agree. Grouping by the nominal change of stability gives the following differences in the proportion settled, computed as replay minus delayed LQR.

| Delay | Cases | Delayed settled | Replay settled | Difference (percentage points) | Paired MC standard error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1–5 ms | 4,563 | 578 | 498 | −1.75 | 0.49 |
| 6–12 ms | 6,561 | 0 | 397 | +6.05 | 0.29 |
| All, including 0 ms | 12,000 | 687 | 1,004 | +2.64 | 0.25 |

For a single rate the summary uses the Wilson score interval at 95%. For differences, it computes the sample standard deviation of within-case binary differences divided by the square root of the number of cases. A zero empirical standard error from identical indicators is not evidence that the underlying rates are equal. The median of paired RMS differences uses only jointly completed pairs. It need not equal a difference of marginal medians.

Holding the delay, drive and noise draws fixed and restoring the nominal plant yields 12,000 settled releases for replay. Varying only base inductance leaves that count unchanged. Varying only resistance gives 1,138 settled releases, and varying only mass gives 977. The [equilibrium equation](stability.md) explains the distinction.

**One position sensor.** Each method sees a delayed scalar. PID uses filtered differences and conditional integration. Observer LQR uses an initial position correction, then fixed poles at exp(−hωs) for s = 1, 1.4 and 1.8. LQG combines a time-varying Kalman filter with clipped LQR. MPC uses the same filter family and plans 12 inputs subject to voltage limits. The last three methods update the estimate at the reading time, retain a one-step prior, and advance a copy through the applied voltages. There is no access to the actual plant parameters. The original [20-step nominal comparison](estimated_mpc.md) is a separate benchmark.

Each method has 216 configurations. The complete Cartesian grids appear in Section 10 of the paper and the function `grids()`. The controller tuple is (Kp, Kd, Ki) for PID, (position weight multiplier, effort weight multiplier, observer rate) for observer LQR and (position weight multiplier, effort weight multiplier, process standard deviation multiplier) for LQG and MPC.

The primary loss assigns 10 to each exit. For complete releases it adds the unsettled indicator, RMS in mm capped at one, and half the fraction of holds at either voltage bound. Lower average loss wins. The alternative maximizes settled count, breaking ties by lower mean loss. Exact ties retain enumeration order.

| Method | Primary parameters | Settled / exits | Secondary parameters | Settled / exits |
| --- | --- | ---: | --- | ---: |
| PID | 775, 24, 4000 | 1 / 1,442 | 1050, 28, 4000 | 5,054 / 3,103 |
| Observer LQR | 256, 8, 260 | 805 / 254 | 16, 0.25, 260 | 762 / 254 |
| LQG | 256, 8, 4 | 734 / 254 | 64, 1, 8 | 760 / 254 |
| MPC | 256, 8, 4 | 734 / 254 | 64, 1, 8 | 760 / 254 |

Both columns use 12,000 evaluation cases. The primary rule heavily penalizes exits. A controller can minimize loss by staying in range with a persistent offset. Equal search budgets do not guarantee equally effective tuning. Some selected parameters are on a grid edge. The data support no general ranking of controller families.

## Numerical safeguards

- [simulate.cpp](simulate.cpp) integrates current, position, velocity and copper loss. The box-constrained quadratic program uses a positive definite condensed Hessian, a feasible active-set iteration and a projected-gradient check. A failed solve aborts the experiment. No fallback controller supplies the answer.
- [crosscheck.py](crosscheck.py) separately evolves flux linkage with DOP853. It recomputes commands, including a dual Ackermann observer and an uncondensed least-squares MPC using SciPy BVLS. The 24 checks include zero delay, nonzero delay, parameter changes, noise and voltage limits. They use the same nominal sampled plant design.
- The Monte Carlo run repeats the primary cases at eight substeps per hold. It checks every exit and settling classification and compares the RMS values. [report.py](report.py) also checks for truncation errors and reconciles every browser subgroup with its full count.
- An MPC move counts as changed if it differs from clipped LQR at the same estimate by more than 10⁻⁷ V. There were 32,460 such moves in 1,067 primary releases. The matched LQG run also closes the loop independently. Identical settling indicators mask real voltage differences.

No trial uses a physical controller. Model exits are numerical stopping events. These calculations cannot determine hardware reliability, safety or real-time execution margins.
