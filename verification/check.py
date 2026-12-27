"""Cross-check the JS engine against a separate flux-linkage simulation."""

import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import eigvals

import design
from design import A, AD, B, BD, K, K_MAG, L_BASE, P, Q, RU, U0, Z0
from reference import flux_state, rhs, run

ROOT = Path(__file__).resolve().parents[1]
# Include a shortened trace and a saturated position-only controller.
CASES = [
    ("open", 0), ("lqr", 0), ("lqr", 5), ("lqr", 6),
    ("predict", 6), ("predict", 30), ("pid", 0), ("pid", 6), ("pid", 10),
]


def dynamics(z, u):
    """Transform the flux derivative back to the current derivative."""
    x, _, i = z
    dx, dv, dflux, *_ = rhs(0., flux_state(z), u)
    dL = -2 * K_MAG * dx / x**2
    return np.array([dx, dv, (dflux - i * dL) / (L_BASE + 2 * K_MAG / x)])


def check_matrices():
    np.testing.assert_allclose(dynamics(Z0, U0), 0., atol=1e-12)
    columns = []
    for step in np.eye(3) * 1e-7:
        columns.append((dynamics(Z0 + step, U0) - dynamics(Z0 - step, U0)) / 2e-7)
    np.testing.assert_allclose(np.column_stack(columns), A, rtol=1e-7, atol=1e-7)
    du = (dynamics(Z0, U0 + 1e-3) - dynamics(Z0, U0 - 1e-3)) / 2e-3
    np.testing.assert_allclose(du, B[:, 0], rtol=1e-9)
    F = AD - BD @ K
    np.testing.assert_allclose(F.T @ P @ F + Q + K.T @ RU @ K, P, rtol=1e-9)
    if max(abs(eigvals(AD))) <= 1 or max(abs(eigvals(F))) >= 1:
        raise AssertionError("Unexpected local stability at zero delay")
    print("PASS  equilibrium, Jacobian, discrete Riccati solution and nominal stability")


def browser_run(mode, delay):
    options = dict(mode=mode, delay=delay, offset=1., limit=12., noise=0, seed=7)
    script = "console.log(JSON.stringify(require('./engine.js').simulate(JSON.parse(process.argv[1]))))"
    return json.loads(subprocess.check_output(
        ["node", "-e", script, json.dumps(options)], cwd=ROOT, timeout=30
    ))


def compare(mode, delay):
    label = f"{mode:7s} d={delay:2d} ms"
    reference = run(mode, delay)
    js = browser_run(mode, delay)
    data = np.array([[row[key] for key in ("t", "x", "v", "i", "u")] for row in js["samples"]])
    full = reference["samples"]
    np.testing.assert_array_equal(data[:, 0], full[:, 0], err_msg=label)
    delta = np.max(np.abs(data[:, 1:] - full[:, 1:]), axis=0)
    # Absolute tolerances in mm, m/s, A and V respectively.
    if not np.all(delta < [1e-4, 1e-5, 1e-4, 1e-3]):
        raise AssertionError(f"{label} excess state or command error {delta}")
    for key in ("exit", "settling", "clipped"):
        if js[key] != reference[key]:
            raise AssertionError(f"{label} {key}: {js[key]} vs {reference[key]}")
    for key in ("energy", "rms", "peakCurrent"):
        np.testing.assert_allclose(js[key], reference[key], atol=1e-5, rtol=0, err_msg=label + key)
    if not reference["balance"] < 1e-9:
        raise AssertionError(f"{label} energy balance failed")
    print(f"PASS  {label}   max |Δx| = {delta[0]:.3g} mm   "
          f"max energy imbalance = {reference['balance']:.3g} J")
    return delta


def check_resistance_offset():
    """Perturb only the plant. Keep the 6 V bias, nominal predictor and gain."""
    delay, actual = 6, 1.01 * design.R
    result = run("predict", delay, resistance=actual)
    # At a positive-current equilibrium, gap and current scale together by 1+epsilon.
    # Substituting six identical commands gives u = U0 + slope * epsilon.
    power = np.linalg.matrix_power(AD, delay)
    response = sum(np.linalg.matrix_power(AD, j) @ BD[:, 0] for j in range(delay))
    slope = -(K[0] @ power @ Z0) / (1 + K[0] @ response)
    epsilon = (actual * design.I0 - U0) / (slope - actual * design.I0)
    expected = 1000 * design.X0 * (1 + epsilon)
    gap = result["samples"][-1, 1]
    np.testing.assert_allclose(gap, expected, rtol=0, atol=1e-6)
    if result["exit"] or result["settling"] is not None or result["balance"] >= 1e-9:
        raise AssertionError("Unexpected response to a 1% resistance increase")
    print(f"PASS  R = {actual:.2f} ohm, gap at 500 ms {gap:.6f} mm, equilibrium {expected:.6f} mm")


if __name__ == "__main__":
    design.check()
    check_matrices()
    check_resistance_offset()
    maxima = np.max([compare(*case) for case in CASES], axis=0)
    print("Worst differences (mm, m/s, A, V):", maxima)
