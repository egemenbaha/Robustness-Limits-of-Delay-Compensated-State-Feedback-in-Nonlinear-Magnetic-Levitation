# Local stability and equilibrium accuracy

**At a delay of 6 ms the replay predictor stabilizes every linearization on this grid. Only 160 of the 2,205 equilibria lie within 0.05 mm of the 10 mm target.** A stable equilibrium can carry a persistent position error. This study concerns the two full-state laws in the browser, with noiseless measurements, a known delay and a 12 V limit. The gain, prediction matrices and bias stay at their nominal values.

## Reproduce the map

From the repository root, use the [verification dependencies](requirements.txt).

```sh
python verification/stability_map.py
python verification/stability_map.py --csv /tmp/maglev-grid.csv
```

The first command checks the calculations and the [generated TeX figure](../paper/stability.tex). The optional second command exports every case. Use `--write` to regenerate the figure after a deliberate design change.

| Variable | Grid including endpoints | Levels |
| --- | --- | ---: |
| Resistance $R$ | 5.40 to 6.60 Ω in steps of 0.06 Ω | 21 |
| Mass $m$ | 45 to 55 g in steps of 0.5 g | 21 |
| Large-gap inductance $L_0$ | 36 to 44 mH in steps of 2 mH | 5 |
| Delay $d$ at 1 kHz | 0 to 12 samples | 13 |

Each of the 57,330 cases uses one plant, delay and feedback law. These are deterministic calculations. They represent a chosen sensitivity range of ±10% around each nominal parameter. No manufacturing tolerances or parameter probabilities are assumed.

## Shifted equilibrium

Let $z=(x,v,i)^\top$ and $z_*=(x_*,0,i_*)^\top$. Each controller receives the full delayed state. The vector $q$ stores the last $d$ applied voltage deviations $a=u-u_*$, oldest first. Near an interior equilibrium both laws give

$$
a_n=-p(z_{n-d}-z_*)-bq.
$$

The delayed LQR uses $p=K$ and $b=0$. The predictor uses the nominal matrices from [the controller design](design.py), with $p=K A_h^d$ and $b_j=K A_h^{d-1-j}B_h$ for $j=0,\ldots,d-1$. At rest the force balance requires $\bar i=\alpha\bar x$ on the positive-current branch, where $\alpha=\sqrt{mg/k}$. Then $\bar u=R\bar i$ and all saved commands equal $\bar u-u_*$. Putting $t=(1,0,\alpha)^\top$ and $c=1+\sum_j b_j$ gives

$$
\bar x=\frac{c u_*+p z_*}{c R\alpha+p t},\qquad \bar z=t\bar x.
$$

All computed equilibria are interior, with gaps from 8.4414 to 12.3538 mm and drive voltages from 4.3244 to 8.5515 V. Voltage clipping is inactive locally. During a finite release it can change the trajectory considerably.

## Delayed state and input history

Let $A',B'$ denote the exact zero-order-hold discretization of the plant Jacobian at $\bar z,\bar u$, using the **actual** parameters. With deviations $\xi=z-\bar z$ and $\eta_j=q_j-(\bar u-u_*)$, advance one sample for $d>0$ as follows.

$$
\begin{aligned}
\xi_{n-d+1} &= A'\xi_{n-d}+B'\eta_0,\\
\eta^+ &= (\eta_1,\ldots,\eta_{d-1},-p\xi_{n-d}-b\eta)^\top .
\end{aligned}
$$

The oldest available state and the applied voltages determine the present state for this deterministic plant. The resulting matrix has dimension $3+d$. For $d=0$ the update matrix is $A'-B'K$.

In each cell the figure shows the maximum spectral radius over the 441 resistance and mass pairs. Blue indicates that each pair has $\rho<1$. Rust indicates at least one pair with $\rho>1$. The counts use unrounded eigenvalues across all five inductances. **Stable** counts locally stable cases. **Both** also requires $|\bar x-x_*|\leq 0.05$ mm.

| Delay (ms) | Delayed LQR stable | Delayed LQR both | Predictor stable | Predictor both |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 2,205 | 320 | 2,205 | 320 |
| 4 | 2,205 | 320 | 2,205 | 210 |
| 5 | 1,680 | 263 | 2,205 | 185 |
| 6 | 6 | 0 | 2,205 | 160 |
| 12 | 0 | 0 | 2,205 | 105 |

The predictor's largest sampled radius is 0.976477 at 12 ms. These finite-grid results do not prove stability between samples, global convergence after a release or settling by 500 ms.

## How wide is the tolerance band?

At fixed mass, invert the equilibrium equation at $x_\pm=x_*\pm0.05$ mm.

$$
R_\pm(m)=\frac{(c u_*+p z_*)/x_\pm-p t}{c\alpha}.
$$

Inductance affects the dynamics but drops out at rest. For the predictor at 50 g, the resistance range that keeps the equilibrium within tolerance narrows as delay increases. At 6 ms even a rise from 6.00 to 6.06 Ω crosses the upper edge.

| Delay (ms) | Resistance interval at 50 g (Ω) | In-band area of the full resistance–mass rectangle |
| ---: | ---: | ---: |
| 0 | 5.85380–6.14475 | 14.85% |
| 6 | 5.94718–6.05230 | 8.51% |
| 12 | 5.97040–6.02931 | 4.92% |

The area fraction is a separate check on the spacing of the grid. At each mass, intersect the interval $[R_-,R_+]$ with the tested resistance range. Integrate its width over the mass range and divide by the rectangle area. The script splits this integral where either edge crosses a resistance limit. At 6 ms the coarse grid places 7.26% of its points in the band, whereas the continuous area is 8.51%. This geometric fraction concerns equilibrium position alone. The delayed LQR has the same equilibrium formula at every delay, even when its poles indicate instability.

## Numerical checks

- At nominal parameters, delayed LQR radii agree with the independent [state-history matrices](design.py). The nominal predictor reproduces the zero-delay radius at every tested delay.
- For both controllers, the script tests all-low and all-high parameter corners at delays 0, 1, 5, 6 and 12. It uses centered differences of the nonlinear one-step map, integrating flux linkage with DOP853 and replaying commands sequentially. This checks both the shifted operating point and the augmented Jacobian.
- The closest sampled radius to unity occurs for delayed LQR at 5 ms, 45 g, 6.54 Ω and 36 mH. Both calculations give approximately 1.00000011. Classifying this case after rounding to the figure's precision would erase its small positive growth rate.
