"""Offline delayed position feedback. See estimated_mpc.md for assumptions."""

import argparse
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import lsq_linear

from design import AD, BD, H, K, P, Q, RU, U0, X0, Z0
from reference import KD, KI, KP, flux_state, rhs, run, state, stored

DELAY, STEPS, HORIZON = 6, 500, 20
LIMIT, SIGMA = 12., 25e-6
C = np.array([1., 0., 0.])
PROCESS = np.diag(np.square([1e-7, 1e-3, 1e-3]))


def position_noise(seed):
    """Match the simulator's paired LCG / Box–Muller draws in metres."""
    def uniform():
        nonlocal seed
        seed = (1664525 * seed + 1013904223) % 2**32
        return (seed + .5) / 2**32

    return np.array([SIGMA * math.sqrt(-2 * math.log(uniform())) *
                     math.cos(2 * math.pi * uniform()) for _ in range(STEPS)])


def condense():
    # At index k the deviation equals S @ initial + T @ planned voltages.
    S, T = np.eye(3), np.zeros((3, HORIZON))
    hessian = RU.item() * np.eye(HORIZON)
    cross = np.zeros((HORIZON, 3))
    for k in range(HORIZON):
        S, T = AD @ S, AD @ T
        T[:, k] += BD[:, 0]
        weight = P if k == HORIZON - 1 else Q
        hessian += T.T @ weight @ T
        cross += T.T @ weight @ S
    # The unconstrained first move must agree with the infinite-horizon gain.
    np.testing.assert_allclose(np.linalg.solve(hessian, cross)[0], K[0], rtol=1e-8)
    factor = np.linalg.cholesky(hessian).T
    return factor, np.linalg.solve(factor.T, -cross)


FACTOR, TARGET = condense()


class EstimatedLQR:
    """Common delayed Kalman estimate, with clipped LQR as the control case."""

    def __init__(self):
        # The release is unknown. Predict zero deviation before the first reading.
        self.mean = np.zeros(3)
        self.cov = np.diag(np.square([.002, .01, .05]))

    def command(self, measured, past):
        # Correct the prior at measurement time j=n-DELAY using only y[j].
        pc = self.cov @ C
        gain = pc / (C @ pc + SIGMA**2)
        corrected = self.mean + gain * (measured - C @ self.mean)
        D = np.eye(3) - np.outer(gain, C)
        posterior = D @ self.cov @ D.T + np.outer(gain, gain) * SIGMA**2
        # The next correction needs the j+1 prior, not the current-time estimate.
        self.mean = AD @ corrected + BD[:, 0] * (past[0] - U0)
        self.cov = AD @ posterior @ AD.T + PROCESS
        current = corrected
        for voltage in past:
            current = AD @ current + BD[:, 0] * (voltage - U0)
        return self.action(current)

    def action(self, current):
        return float(np.clip(U0 - K[0] @ current, 0., LIMIT))


class EstimatedMPC(EstimatedLQR):
    def __init__(self):
        super().__init__()
        self.solves = self.active = 0
        self.max_residual = self.max_difference = 0.

    def action(self, current):
        lo, hi = -U0, LIMIT - U0
        target = TARGET @ current
        solution = lsq_linear(FACTOR, target, bounds=(lo, hi), method="bvls", tol=1e-10)
        plan = solution.x
        gradient = FACTOR.T @ (FACTOR @ plan - target)
        residual = np.max(abs(plan - np.clip(plan - gradient, lo, hi)))
        if not solution.success or not residual < 1e-8 or not np.all((lo <= plan) & (plan <= hi)):
            raise AssertionError(f"Failed constrained solve, projected residual {residual}")
        self.max_residual = max(self.max_residual, residual)
        self.active += int(np.any(solution.active_mask))
        self.solves += 1
        applied = float(U0 + plan[0])
        self.max_difference = max(self.max_difference, abs(applied - super().action(current)))
        return applied


class PositionPID:
    def __init__(self, gains=(KP, KD, KI)):
        self.gains = gains
        self.last = None
        self.integral = self.derivative = 0.

    def command(self, e, past):
        if self.last is not None:
            self.derivative = .5 * (self.derivative + (e - self.last) / H)
        self.last = e
        candidate = self.integral + H * e
        kp, kd, ki = self.gains
        raw = U0 + kp * e + kd * self.derivative + ki * candidate
        if not ((raw > LIMIT and e > 0) or (raw < 0 and e < 0)):
            self.integral = candidate
        return float(np.clip(raw, 0., LIMIT))


def trial(controller, noise):
    """The plant alone sees true states. The controller receives one delayed scalar."""
    y = flux_state(Z0 + np.array([.001, 0., 0.]))
    initial = stored(y)
    states, commands, measurements = [state(y)], [], []
    for n in range(STEPS):
        measurements.append(states[-1][0] - X0 + noise[n])
        u = U0 if n < DELAY else controller.command(measurements[n - DELAY], commands[-DELAY:])
        if not 0 <= u <= LIMIT:
            raise AssertionError("Voltage limit violated")
        commands.append(u)
        sol = solve_ivp(rhs, (0, H), y, args=(u,), method="DOP853",
                        t_eval=H * np.arange(1, 5) / 4, atol=1e-12, rtol=1e-10)
        if not sol.success or not np.all((.001 < sol.y[0]) & (sol.y[0] < .020)):
            raise AssertionError(f"Integration failure or gap outside model range at {n} ms")
        y = sol.y[:, -1]
        if not abs(stored(y) - initial + y[3] - y[4]) < 1e-9:
            raise AssertionError("Energy balance failed")
        states.append(state(y))
    errors = 1000 * (np.asarray(states)[:, 0] - X0)
    outside = np.flatnonzero(abs(errors) > .05)
    start = int(outside[-1] + 1) if outside.size else 0
    return {"rms": np.sqrt(np.mean(errors**2)), "energy": y[3],
            "settling": start if start <= STEPS - 50 else None,
            "states": np.asarray(states), "commands": commands}


def main(count):
    # Check plant, delay indexing and PID implementation on the original release.
    baseline = trial(PositionPID(), np.zeros(STEPS))
    original = run("pid", DELAY)["samples"]
    np.testing.assert_allclose(baseline["states"] * [1000, 1, 1], original[:, 1:4], atol=1e-10)
    np.testing.assert_allclose(baseline["commands"], original[:-1, 4], atol=1e-10)

    print("Paired trials, 6 ms latency, 25 µm position noise, 0–12 V")
    print("seed    PID RMS (mm)   MPC RMS (mm)   PID settle (ms)   MPC settle (ms)")
    results = {"PID": [], "MPC": [], "Estimated LQR": [], "Alternative PID": []}
    solves, active, residual, difference = 0, 0, 0., 0.
    for seed in range(count):
        noise = position_noise(seed)
        mpc = EstimatedMPC()
        a, b = trial(PositionPID(), noise), trial(mpc, noise)
        # Replay the entire nonlinear release with each alternative in control.
        lqr = trial(EstimatedLQR(), noise)
        alternative = trial(PositionPID((895., 29.5, 1.)), noise)
        results["Estimated LQR"].append(lqr)
        results["Alternative PID"].append(alternative)
        difference = max(difference, mpc.max_difference)
        np.testing.assert_allclose(lqr["states"][:, 0], b["states"][:, 0], rtol=0, atol=1e-12)
        results["PID"].append(a)
        results["MPC"].append(b)
        print(f"{seed:4}    {a['rms']:.6f}       {b['rms']:.6f}"
              f"       {str(a['settling']):>6}            {str(b['settling']):>6}")
        solves += mpc.solves
        active += mpc.active
        residual = max(residual, mpc.max_residual)
    if solves != count * (STEPS - DELAY):
        raise AssertionError("Unexpected number of MPC decisions")
    for name, runs in results.items():
        settled = [r["settling"] for r in runs if r["settling"] is not None]
        print(f"{name}  median RMS {np.median([r['rms'] for r in runs]):.6f} mm, "
              f"median copper loss {np.median([r['energy'] for r in runs]):.6f} J, "
              f"settled {len(settled)}/{count}")
    print(f"{solves} successful solves, {active} with active bounds, "
          f"max projected residual {residual:.3g}")
    print(f"Max applied voltage difference from clipped LQR at the same estimate: {difference:.3g} V")
    if difference >= 1e-9:
        raise AssertionError("MPC first moves differ from clipped LQR on this benchmark")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=10, help="paired seeds from 0, default 10")
    args = parser.parse_args()
    if not 1 <= args.trials <= 100:
        parser.error("--trials must be between 1 and 100")
    main(args.trials)
