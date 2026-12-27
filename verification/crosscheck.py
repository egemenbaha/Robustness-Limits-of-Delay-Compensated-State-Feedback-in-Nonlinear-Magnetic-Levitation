"""Independent closed-loop check of simulate.cpp. Run python verification/crosscheck.py.

Use fixed diagnostic controllers and fresh sensor errors. No tuning or study
outputs are read. Only the nominal discrete design and units are shared.
"""
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_discrete_are
from scipy.optimize import lsq_linear

import robustness as rb
from design import AD, BD, G, H, K, K_MAG, Q, RU, U0, Z0
from estimated_mpc import PROCESS, SIGMA


def action_design(scales):
    """Build the original stacked least-squares problem, without a condensed Hessian."""
    position, effort, _ = scales
    q, r = Q.copy(), RU * effort
    q[0, 0] *= position
    terminal = solve_discrete_are(AD, BD, q, r)
    gain = np.linalg.solve(r + BD.T @ terminal @ BD, BD.T @ terminal @ AD)[0]
    blocks, targets = [np.sqrt(r.item()) * np.eye(rb.P)], [np.zeros((rb.P, 3))]
    powers = [np.linalg.matrix_power(AD, j) for j in range(rb.P + 1)]
    for t in range(1, rb.P + 1):
        root = np.linalg.cholesky(terminal if t == rb.P else q).T
        response = np.zeros((3, rb.P))
        for j in range(t):
            response[:, j] = powers[t-1-j] @ BD[:, 0]
        blocks.append(root @ response)
        targets.append(-root @ powers[t])
    return gain, np.vstack(blocks), np.vstack(targets)


def pole_gain(rate):
    """Dual Ackermann formula for the observer injection before prediction."""
    poles = np.exp(-H * rate * np.array([1., 1.4, 1.8]))
    poly = np.eye(3)
    for p in poles:
        poly = poly @ (AD - p * np.eye(3))
    observability = np.vstack([np.linalg.matrix_power(AD, j)[0] for j in range(3)])
    injection = poly @ np.linalg.solve(observability, [0., 0., 1.])
    return np.linalg.solve(AD, injection)


def reference(mode, params, row):
    resistance, inductance, mass, d, limit = row[:5]
    d = int(d)
    sensor_errors = row[5:]
    if mode in (1, 2, 3):
        gain, matrix, target = action_design(params)
        estimate = np.zeros(3)
        cov = np.diag(np.square([.002, .01, .05]))
        if mode == 1:
            injection = pole_gain(params[2])
    else:
        gain = K[0]
    # Propagate from measurement time by a finite convolution of actual inputs.
    shift = np.linalg.matrix_power(AD, d)
    impulse = np.array([np.linalg.matrix_power(AD, j) @ BD[:, 0] for j in reversed(range(d))])

    def rates(t, y, voltage):
        x, v, flux, _ = y
        current = flux / (inductance + 2 * K_MAG / x)
        return [v, G - K_MAG * (current / x)**2 / mass, voltage - resistance * current,
                resistance * current**2]

    path = np.full((rb.N + 1, 4), np.nan)
    y = np.array([.011, 0., inductance + 2 * K_MAG / .011, 0.])
    peak, integral, derivative, changed = 1., 0., 0., 0
    exit_ms = 0.
    for n in range(rb.N + 1):
        path[n, :3] = y[0], y[1], y[2] / (inductance + 2 * K_MAG / y[0])
        if n == rb.N:
            break
        j = n - d
        voltage = U0
        if j >= 0:
            error = path[j, :3] - Z0
            error[0] += sensor_errors[j]
            if mode == 0:
                kp, kd, ki = params
                p = error[0]
                if j:
                    derivative = (derivative + (p - previous) / H) / 2
                previous = p
                trial = integral + H * p
                voltage += kp * p + kd * derivative + ki * trial
                if (voltage - np.clip(voltage, 0., limit)) * p <= 0:
                    integral = trial
            else:
                if mode in (1, 2, 3):
                    # Propagate the previous posterior only when the next reading arrives.
                    if j:
                        estimate = AD @ estimate + BD[:, 0] * (path[j-1, 3] - U0)
                    if mode == 1:
                        correction = injection if j else np.array([1., 0., 0.])
                    else:
                        correction = cov[:, 0] / (cov[0, 0] + SIGMA**2)
                        posterior = cov - np.outer(correction, cov[0])
                        cov = AD @ posterior @ AD.T + params[2]**2 * PROCESS
                    estimate += correction * (error[0] - estimate[0])
                    error = estimate
                if d and mode != 4:
                    error = shift @ error + (path[j:n, 3] - U0) @ impulse
                voltage -= gain @ error
                if mode == 3:
                    solution = lsq_linear(matrix, target @ error, bounds=(-U0, limit-U0),
                                          method="bvls", tol=1e-11)
                    if not solution.success:
                        raise AssertionError(solution.message)
                    first = U0 + solution.x[0]
                    changed += int(abs(first - np.clip(voltage, 0., limit)) > 1e-7)
                    voltage = first
        path[n, 3] = np.clip(voltage, 0., limit)
        sol = solve_ivp(rates, (0, H), y, args=(path[n, 3],), method="DOP853",
                        t_eval=H * np.arange(1, 5) / 4, atol=1e-13, rtol=1e-11)
        if not sol.success:
            raise AssertionError(sol.message)
        x, _, flux, _ = sol.y
        stop = np.flatnonzero((x <= .001) | (x >= .020))
        if stop.size:
            exit_ms = n + (stop[0] + 1) / 4
            break
        peak = max(peak, np.max(np.abs(flux / (inductance + 2 * K_MAG / x))))
        y = sol.y[:, -1]

    bound = np.count_nonzero((path[:, 3] == 0) | (path[:, 3] == limit))
    if exit_ms:
        return path, [exit_ms, -1, np.nan, np.nan, np.nan, np.nan, bound, changed]
    errors = 1000 * (path[:, 0] - Z0[0])
    start = np.flatnonzero(abs(errors) > .05)[-1] + 1
    return path, [0, start if start <= rb.N - 50 else -1, np.sqrt(np.mean(errors**2)),
                  y[3], peak, errors[-1], bound, changed]


def main():
    rng = np.random.default_rng(42)
    rows = np.array([
        np.r_[6., .040, .050, 0, 12, np.zeros(rb.N)],
        np.r_[6.18, .038, .049, 6, 8, rng.normal(0., SIGMA, rb.N)],
        np.r_[6.6, .044, .055, 12, 8, rng.normal(0., SIGMA, rb.N)],
        # A deterministic corner where future bounds change MPC's first action.
        np.r_[5.4, .044, .045, 11, 8, np.zeros(rb.N)],
    ])
    # Fixed diagnostic cases. Changes to the tuning grids cannot change these settings.
    keys = [(775, 24, 4000), (256, 8, 260), (256, 8, 4), (256, 8, 4)]
    configs = [rb.controller(keys[0])]
    for mode, key in enumerate(keys[1:], 1):
        gain, policy, hessian = rb.costs(*key[:2])
        configs.append(rb.controller(gain, rb.observer(mode, key[2]), policy, hessian))
    configs += [rb.controller(K), rb.controller(K)]
    worst = np.zeros(4)
    with TemporaryDirectory() as work:
        kernel = rb.compile_kernel(work)
        for mode, cfg in enumerate(configs):
            out, paths = rb.run(kernel, mode, rows, cfg, trace=True)
            for row, metrics, actual in zip(rows, out, paths):
                label = f"{rb.NAMES[mode]} d={row[3]:.0f} ms"
                expected, summary = reference(mode, keys[mode] if mode < 4 else None, row)
                np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected), err_msg=label)
                delta = np.nanmax(abs(actual - expected), axis=0)
                worst = np.maximum(worst, delta)
                if not np.all(delta < [1e-9, 1e-7, 1e-6, 2e-5]):
                    raise AssertionError(f"{label} excess state or command error {delta}")
                np.testing.assert_allclose(metrics[:8], summary, atol=1e-5, rtol=0, err_msg=label)
            if mode == 3 and out[-1, 7] == 0:
                raise AssertionError("MPC check did not exercise a changed first action")
            print(f"PASS  {rb.NAMES[mode]} ({len(rows)} diagnostic releases)")
            if mode in (2, 3):
                print(f"      11 ms corner: RMS {out[-1, 2]:.6f} mm, "
                      f"{out[-1, 6]:.0f} commands at bounds")
            if mode == 3:
                print(f"      {out[-1, 7]:.0f}/{rb.N-rows[-1, 3]:.0f} MPC first moves "
                      "differ from clipped LQR at the same estimate")
    print("Maximum errors (m, m/s, A, V):", worst)


if __name__ == "__main__":
    main()
