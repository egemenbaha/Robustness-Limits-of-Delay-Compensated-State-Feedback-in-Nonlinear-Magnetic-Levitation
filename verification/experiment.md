# Does one force coefficient explain both bench recordings?

**The two recordings require different force coefficients at the recorded sensor scales.**
The direction of the acceleration discrepancy depends on which coefficient we use.
This checks the shared mechanical equation against external observations.
The apparatus, feedback law and electrical model differ from those in the browser.

## Reproduce the comparison

The recordings accompany Cuauhtémoc Guerrero, Marcos A. González Olvera and Carlos M. Ortiz Cervantes,
[*Integral Action and Reduced-Order Observer-Based Control for a Magnetic Levitation System*](https://github.com/drxuno/IEEELatAm2026MagLev/tree/e9e2e4ac27d791744803e10c6aeb247f3c99007b)
([IEEE Latin America Transactions 24, 529–537, 2026](https://doi.org/10.1109/TLA.2026.11488418)). We inspected both files at the linked revision.
The repository lists no explicit dataset license. Obtain the originals from
the authors' repository and place them together outside this project.

- [MagLevExpSinmat.mat](https://github.com/drxuno/IEEELatAm2026MagLev/blob/e9e2e4ac27d791744803e10c6aeb247f3c99007b/MagLevExpSinmat.mat) contains 95,185 samples.
- [MagLevExpmat2.mat](https://github.com/drxuno/IEEELatAm2026MagLev/blob/e9e2e4ac27d791744803e10c6aeb247f3c99007b/MagLevExpmat2.mat) contains 283,281 samples.

From the project root, in a Python environment with the [verification dependencies](requirements.txt), run

```sh
python verification/experiment.py /path/to/recordings
```

The [script](experiment.py) checks file hashes before loading the matrices.
Rows 1, 2 and 4 of `maglevexp` give time, position and measured current.
We interpret them as seconds, downward gap in metres and amperes following
[the authors' description](https://github.com/drxuno/IEEELatAm2026MagLev/blob/e9e2e4ac27d791744803e10c6aeb247f3c99007b/README.md)
and [initialization equations](https://github.com/drxuno/IEEELatAm2026MagLev/blob/e9e2e4ac27d791744803e10c6aeb247f3c99007b/MagLevInit2.m).
We use the measured position and ignore
the controller's estimates of current and velocity.

## Test the mechanical equation

For the external apparatus the initialization script uses $m=0.068$ kg,
$g=9.79$ m/s² and $C=K_m/2=4.25\times 10^{-5}$ N m²/A². The factor of two
matters. In this convention the predicted downward acceleration is
$g-(C/m)(i/x)^2$. Substituting the simulator's parameters would test a different plant.

Taking two differences of a noisy position at 1 ms spacing amplifies measurement errors.
Instead, average the equation over successive one-second windows. For local time
$0\le t\le T$ with $T=1$ s, choose $w(t)=\sin^2(\pi t/T)$.
Both $w$ and its first derivative vanish at the endpoints. Integrating twice by
parts moves both derivatives from the measured position to the known weight.

$$
A = \frac{\int_0^T x(t)w''(t)\,dt}{\int_0^T w(t)\,dt}
  = \frac{\int_0^T x''(t)w(t)\,dt}{\int_0^T w(t)\,dt},
\qquad
Q = \frac{\int_0^T (i(t)/x(t))^2 w(t)\,dt}{\int_0^T w(t)\,dt}.
$$

Evaluate the integrals by the trapezoidal rule. The signed residual in each window is
$e=g-CQ/m-A$. A positive value means the model predicts more downward acceleration
than the observations imply. We also compute the coefficient $C_{\rm eff}=m(g-A)/Q$
that would exactly balance this window. This is a diagnostic derived from the same
data, so it cannot independently validate the model.

## Results and limitations

The signal reaches 0 or 14 mm near startup in the sinusoidal run and near the end of
the step run. We chose the trim after inspecting the traces. We drop 20 seconds from
each end of both recordings and retain every complete one-second window on integer
boundaries. Adjacent windows share an endpoint.

| Reference | Interval (s) | Windows | Mean signed residual (m/s²) | RMS residual (m/s²) | Median effective C (N m²/A²) |
| --- | --- | ---: | ---: | ---: | ---: |
| Sinusoidal | 20–75 | 55 | +1.434 | 1.452 | 4.966 × 10⁻⁵ |
| Steps | 20–263 | 243 | −2.261 | 2.293 | 3.453 × 10⁻⁵ |

Trimming 25 seconds instead gives mean residuals of +1.431 and −2.269 m/s².
These values use the active force constant in the initialization script.

### How sensitive is the result to calibration?

With 20 s trimmed at each end, replacing only the active $K_m$ with the alternative
6.5308 × 10⁻⁵ N m²/A² commented in [MagLevInit2.m](https://github.com/drxuno/IEEELatAm2026MagLev/blob/e9e2e4ac27d791744803e10c6aeb247f3c99007b/MagLevInit2.m)
gives **+3.370 and +0.531 m/s²**. The sign reversal therefore depends on the assumed constant.
We did not refit either sensor scale. This sensitivity check does not select a calibration.

At those scales the effective $C$ ranges from 4.690 to 5.232 for the sinusoid and
3.267 to 3.624 for the steps, in units of 10⁻⁵ N m²/A². These empirical ranges do
not overlap. The RMS of the weighted acceleration is only 0.000430 and 0.000389 m/s²,
respectively. This averaging mainly tests quasi-static force balance.

The observed gap ranges differ (7.479–9.439 mm versus
6.879–8.148 mm). Sensor offsets, current calibration, uncertainty in gap origin and
omitted forces can all change the inferred coefficient. The recordings alone do
not isolate their effects. The windows are correlated, and the averaging suppresses
rapid dynamics. The figures therefore describe force balance on this timescale.
They cannot establish hardware safety, closed-loop stability or the relative
performance of the simulated controllers.
