"""Nonlinear, noiseless reference with magnetic flux linkage as a state.

The controller works in SI gap, velocity and current coordinates. The plant
uses a different state and solver than the browser. Returned samples use
the same display units as the browser: ms, mm, m/s, A and V.
"""

import numpy as np
from scipy.integrate import solve_ivp

from design import AD, BD, G, H, I0, K, K_MAG, L_BASE, M, R, U0, X0, Z0

KP, KD, KI = 1200., 30., 125.


def flux_state(z):
    x, v, i = z
    return np.array([x, v, (L_BASE + 2 * K_MAG / x) * i, 0., 0.])


def state(y):
    x, v, flux = y[:3]
    return np.array([x, v, flux * x / (L_BASE * x + 2 * K_MAG)])


def rhs(t, y, u, resistance=R):
    """Evolve gap, velocity, flux linkage, copper loss and electrical work."""
    x, v, flux = y[:3]
    i_over_x = flux / (L_BASE * x + 2 * K_MAG)
    i = i_over_x * x
    return [v, G - K_MAG * i_over_x**2 / M, u - resistance * i, resistance * i**2, u * i]


def stored(y):
    x, v, i = state(y)
    return 0.5 * (M * v**2 + y[2] * i) - M * G * x


def predict(error, commands):
    """Evaluate the finite-horizon convolution rather than iterating the state."""
    power = np.eye(3)
    response = np.zeros(3)
    for u in reversed(commands):
        response += power @ BD[:, 0] * (u - U0)
        power = power @ AD
    return power @ error + response


def run(mode, delay, offset=1.0, limit=12.0, *, resistance=R):
    """Simulate a release from rest using ideal, delayed measurements."""
    if mode not in ("open", "lqr", "predict", "pid") or not 0 <= delay <= 30:
        raise ValueError("Invalid mode or delay")
    y = flux_state(Z0 + np.array([0.001 * offset, 0, 0]))
    initial = stored(y)
    errors, commands, samples = [], [], []
    peak, balance, clipped, exited = I0, 0., 0, False
    last, integral, derivative = None, 0., 0.

    for n in range(501):
        x, v, i = state(y)
        errors.append(np.array([x, v, i]) - Z0)
        raw = U0
        if n >= delay and mode != "open":
            error = errors[n - delay]
            if mode == "pid":
                e = error[0]
                if last is not None:
                    derivative = 0.5 * derivative + 0.5 * (e - last) / H
                last = e
                candidate = integral + H * e
                raw = U0 + KP * e + KD * derivative + KI * candidate
                if not ((raw > limit and e > 0) or (raw < 0 and e < 0)):
                    integral = candidate
            else:
                if mode == "predict":
                    error = predict(error, commands[n - delay:])
                raw = U0 - K[0] @ error
        u = float(np.clip(raw, 0, limit))
        samples.append([n, 1000 * x, v, i, u])
        if n == 500:
            break
        commands.append(u)
        clipped += int(u != raw)
        # Recompute the zero-order hold using this solver's own trajectory.
        # The quarter-sample output grid matches the exit and peak tests in JS.
        sol = solve_ivp(rhs, (0, H), y, args=(u, resistance), method="DOP853",
                        t_eval=H * np.arange(1, 5) / 4, atol=1e-12, rtol=1e-10)
        if not sol.success:
            raise RuntimeError(sol.message)
        for j, y in enumerate(sol.y.T, 1):
            x, v, i = state(y)
            peak = max(peak, abs(i))
            balance = max(balance, abs(stored(y) - initial + y[3] - y[4]))
            if not 0.001 < x < 0.020:
                samples.append([n + j / 4, 1000 * x, v, i, u])
                exited = True
                break
        if exited:
            break

    data = np.array(samples)
    gap_error = data[:, 1] - X0 * 1000
    outside = np.flatnonzero(abs(gap_error) > 0.05)
    start = int(outside[-1] + 1) if outside.size else 0
    return {
        "samples": data,
        "exit": exited,
        "settling": start if not exited and start <= 450 else None,
        "rms": np.sqrt(np.mean(gap_error**2)),
        "energy": y[3],
        "peakCurrent": peak,
        "clipped": clipped,
        "balance": balance,
    }
