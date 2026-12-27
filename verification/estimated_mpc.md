# Estimating the state from a delayed gap measurement

This optional offline experiment asks whether a controller can recover from a 1 mm release using only a position sensor. All four controllers receive the same sequence of additive errors in each trial. Each sees its own trajectory through that sensor. No controller receives true velocity or current.

## Reproduce the comparison

From the repository root, use a Python environment with the existing verification dependencies. Omit `--trials 100` for a shorter check with ten seeds.

```sh
python -m pip install -r verification/requirements.txt
python verification/estimated_mpc.py --trials 100
```

The nominal 50 g ball starts at rest with an 11 mm gap, 1 A current and a 10 mm target. A 6 V bias holds until the first reading arrives at 6 ms. All controllers run at 1 kHz with 0–12 V commands. Position noise has a nominal standard deviation of 25 µm. Seeds 0–99 use the browser's generator. Consecutive seeds can produce correlated initial errors. We report descriptive counts for this set of releases. The nonlinear plant evolves in flux-linkage coordinates using DOP853.

| Controller | Median gap RMS (mm) | Median copper loss (J) | Settled by 500 ms |
| --- | ---: | ---: | ---: |
| Position PID | 0.595891 | 3.157719 | 0/100 |
| Alternative position PID | 0.414517 | 3.130983 | 93/100 |
| Kalman filter and clipped LQR | 0.264503 | 3.055375 | 100/100 |
| Kalman filter and constrained MPC | 0.264503 | 3.055375 | 100/100 |

RMS uses all 501 true gap samples from each run. Settling requires the last 50 ms or more of samples to remain within 0.05 mm of the target. An exit from the model range fails this benchmark. All 400 traces completed.

## Method

Both state feedback controllers use the same filter. The filter estimates deviations in gap, velocity and current. Its initial mean is zero, so it has no knowledge of the actual release offset. The initial standard deviations are 2 mm, 0.01 m/s and 0.05 A. The assumed per-step process standard deviations are 0.1 µm, 0.001 m/s and 0.001 A. Both covariance matrices are diagonal at initialization. The process covariance models uncertainty in the linear approximation.

At step $n$ the newest available measurement belongs to $j=n-6$. The Kalman filter corrects its prior at $j$ using this scalar measurement and a Joseph covariance update. It saves the one-step prior for the next measurement. A separate copy of the corrected estimate advances to $n$ using the six voltages actually applied since $j$.

MPC minimizes a 20-step quadratic cost over voltage deviations $w=u-6$ from the bias. It uses the sampled linear dynamics and the same weights and terminal Riccati matrix as [the LQR design](design.py).

$$
J = \sum_{k=0}^{19} (e_k^T Q e_k + R_u w_k^2) + e_{20}^T P e_{20}, \qquad -6 \le w_k \le 6.
$$

Eliminating the states yields a positive definite quadratic in the voltages. A Cholesky factor converts this into bounded linear least squares. Only the first command is applied. The script checks solver success, voltage feasibility and a projected gradient residual below $10^{-8}$ for every solve. It also checks the unconstrained first gain against LQR, the noiseless PID trajectory against the reference and the energy balance of each run.

## Which part of the controller matters?

All 49,400 plans converged. Only 79 plans had active voltage bounds. At each decision we also computed the nominal LQR action from the same estimate, clipped to 0–12 V. The first actions agreed to within 10⁻⁹ V. Running the nonlinear plant again with clipped LQR in control reproduced the sampled gap traces to within 10⁻¹² m. Under these conditions, estimating and advancing the state was sufficient to match the MPC result. Future voltage constraints could change the first action in other conditions.

The browser PID uses (Kp, Kd, Ki) = (1200, 30, 125) in SI units. The alternative uses (895, 29.5, 1) with the same derivative filter and integral rule. For this exploratory comparison, we screened gains on the noiseless release and retained those that settled. The grid used Kp from 665 to 1225 in steps of 10, Kd from 12 to 35 in steps of 0.5 and Ki in {1, 25, 50, 100, 125, 250, 500, 700, 1100, 1500, 2500, 5000}. We ranked candidates on seeds 1000–1015 by settled count, breaking ties by lower median RMS. The script replays the selected gains on seeds 0–99. The outcome is sensitive to tuning.

The process covariance is illustrative. The offline calculations do not establish hardware performance, real-time feasibility or stability outside these conditions.
