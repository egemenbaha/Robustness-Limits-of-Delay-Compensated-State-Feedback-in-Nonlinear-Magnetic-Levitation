"""Local full-state stability at the actual equilibrium. See stability.md."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm

from design import AD, BD, G, H, K, K_MAG, L_BASE, M, R, U0, X0, Z0, delay_matrix

ARTIFACT = Path(__file__).resolve().parents[1] / "paper" / "stability.tex"
DELAYS = range(13)
MODES = ("Delayed LQR", "Predictor")
INDUCTANCES = L_BASE * np.arange(90, 111, 5) / 100
PAIRS = list(product(R * np.arange(90, 111) / 100, M * np.arange(90, 111) / 100))
BAND = 0.00005  # m
LIMIT = 12.  # V


def law(predict, delay):
    """u[n] - U0 = -p @ (z[n-d] - Z0) - b @ past, oldest voltage deviation first."""
    if not predict:
        return K[0], np.zeros(delay)
    p = K[0].copy()
    b = np.empty(delay)
    for j in reversed(range(delay)):
        b[j] = p @ BD[:, 0]
        p = p @ AD
    return p, b


def operating_point(p, b, resistance, mass):
    """Unsaturated branch with positive current and zero velocity."""
    t = np.array([1., 0., np.sqrt(mass * G / K_MAG)])
    c = 1 + b.sum()
    x = (c * U0 + p @ Z0) / (c * resistance * t[2] + p @ t)
    z = x * t
    u = resistance * z[2]
    if not (.001 < x < .020 and 0 < u < LIMIT):
        raise ValueError("The chosen equilibrium is outside the interior region")
    if abs(c * (u - U0) + p @ (z - Z0)) > 1e-11:
        raise AssertionError("Static control equation failed")
    return z, u


def resistance_band(p, b):
    """Invert the equilibrium equation at the target bounds for nominal mass."""
    t = np.array([1., 0., np.sqrt(M * G / K_MAG)])
    c = 1 + b.sum()
    return ((c * U0 + p @ Z0) / (X0 + np.array([-BAND, BAND])) - p @ t) / (c * t[2])


def band_fraction(p, b):
    """Fraction of the continuous R-m rectangle with an in-band equilibrium."""
    # For f = m/M each edge R(f) = offset + (R(1) - offset) / sqrt(f).
    low, high = resistance_band(p, b)
    offset = -p[2] / (1 + b.sum())
    rlo, rhi = .9 * R, 1.1 * R

    def width(f):
        left = offset + (low - offset) / np.sqrt(f)
        right = offset + (high - offset) / np.sqrt(f)
        return max(0., min(right, rhi) - max(left, rlo))

    # Split the integral where a tolerance edge crosses a resistance limit.
    cuts = [((edge - offset) / (r - offset))**2 for edge in (low, high) for r in (rlo, rhi)]
    area, error = quad(width, .9, 1.1, points=[f for f in cuts if .9 < f < 1.1])
    if error > 1e-10:
        raise ArithmeticError("Band area quadrature did not converge")
    return area / (.2 * (rhi - rlo))


def transition(z, resistance, inductance, p, b):
    """Jacobian in delayed plant state and the d most recent voltages."""
    x, _, i = z
    L = inductance + 2 * K_MAG / x
    # Augment the continuous Jacobian with a constant voltage for one hold.
    jac = np.array([[0, 1, 0, 0],
                    [2 * G / x, 0, -2 * G / i, 0],
                    [0, 2 * K_MAG * i / (x**2 * L), -resistance / L, 1 / L],
                    [0, 0, 0, 0]])
    hold = expm(H * jac)[:3]
    if not b.size:
        return hold[:, :3] - hold[:, 3:] * p
    mat = np.zeros((3 + b.size, 3 + b.size))
    mat[:3, :4] = hold
    mat[3:-1, 4:] = np.eye(b.size - 1)
    mat[-1, :3], mat[-1, 3:] = -p, -b
    return mat


def radius(mat):
    poles = np.linalg.eigvals(mat)
    if not np.all(np.isfinite(poles)):
        raise ArithmeticError("Non-finite poles")
    return np.max(np.abs(poles))


def numerical_derivative(predict, delay, resistance, inductance, mass, center):
    """Differentiate the nonlinear flux evolution and iterative controller replay."""
    def tick(w):
        estimated = w[:3] - Z0
        if predict:
            for a in w[3:]:
                estimated = AD @ estimated + BD[:, 0] * a
        anew = np.clip(U0 - K[0] @ estimated, 0., LIMIT) - U0
        voltage = U0 + (w[3] if delay else anew)

        def rhs(_, y):
            x, v, flux = y
            ratio = flux / (inductance * x + 2 * K_MAG)
            return v, G - K_MAG * ratio**2 / mass, voltage - resistance * ratio * x

        x, v, i = w[:3]
        sol = solve_ivp(rhs, (0., H), [x, v, i * (inductance + 2 * K_MAG / x)],
                        method="DOP853", rtol=1e-12, atol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        x, v, flux = sol.y[:, -1]
        z = np.array([x, v, flux / (inductance + 2 * K_MAG / x)])
        return np.r_[z, w[4:], anew] if delay else z

    np.testing.assert_allclose(tick(center), center, rtol=0, atol=1e-11)
    increments = np.r_[1e-8, 1e-6, 1e-6, np.full(delay, 1e-5)]
    return np.column_stack([(tick(center + h) - tick(center - h)) / (2 * step)
                            for h, step in zip(np.diag(increments), increments)])


def validate():
    base = radius(delay_matrix(0))
    for predict, delay in product((False, True), DELAYS):
        p, b = law(predict, delay)
        z, _ = operating_point(p, b, R, M)
        rho = radius(transition(z, R, L_BASE, p, b))
        np.testing.assert_allclose(rho, base if predict else radius(delay_matrix(delay)),
                                   rtol=0, atol=1e-10)
    for predict, delay, mult in product((False, True), (0, 1, 5, 6, 12), (.9, 1.1)):
        r, l, m = R * mult, L_BASE * mult, M * mult
        p, b = law(predict, delay)
        z, u = operating_point(p, b, r, m)
        analytic = transition(z, r, l, p, b)
        center = np.r_[z, np.full(delay, u - U0)]
        numeric = numerical_derivative(predict, delay, r, l, m, center)
        np.testing.assert_allclose(analytic, numeric, rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(radius(analytic), radius(numeric), rtol=0, atol=1e-7)
    print("PASS  nominal radii and 20 nonlinear one-step Jacobian checks")


def sweep():
    # Axes are controller, delay, inductance, (resistance, mass).
    rho = np.empty((len(MODES), len(DELAYS), len(INDUCTANCES), len(PAIRS)))
    gap, voltage = np.empty_like(rho), np.empty_like(rho)
    for mode, delay in product(range(len(MODES)), DELAYS):
        p, b = law(mode == 1, delay)
        for j, (r, m) in enumerate(PAIRS):
            z, u = operating_point(p, b, r, m)
            gap[mode, delay, :, j] = z[0]
            voltage[mode, delay, :, j] = u
            for k, l in enumerate(INDUCTANCES):
                rho[mode, delay, k, j] = radius(transition(z, r, l, p, b))
    if np.min(abs(rho - 1)) < 1e-9 or np.min(abs(abs(gap - X0) - BAND)) < 1e-12:
        raise ArithmeticError("Threshold proximity requires a higher precision check")
    np.testing.assert_allclose(rho[0, 0], rho[1, 0], rtol=0, atol=1e-11)
    # Check the classification closest to the unit circle independently.
    idx = np.unravel_index(np.argmin(abs(rho - 1)), rho.shape)
    mode, delay, k, j = idx
    r, m = PAIRS[j]
    z, u = operating_point(*law(mode == 1, delay), r, m)
    center = np.r_[z, np.full(delay, u - U0)]
    numeric = numerical_derivative(mode == 1, delay, r, INDUCTANCES[k], m, center)
    np.testing.assert_allclose(radius(numeric), rho[idx], rtol=0, atol=1e-8)
    if (radius(numeric) < 1) != (rho[idx] < 1):
        raise AssertionError("Closest pole changed classification in the nonlinear check")
    print(f"Nearest boundary at {MODES[mode]}, d={delay}, R={r:g}, m={m:g}, "
          f"L0={INDUCTANCES[k]:g}, analytic {rho[idx]:.10f}, numerical {radius(numeric):.10f}")
    return rho, gap, voltage


def export(path, rho, gap, voltage):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["controller", "delay_ms", "L0_H", "R_ohm", "m_kg", "gap_m", "voltage_V",
                         "spectral_radius", "stable", "in_band"])
        for idx in np.ndindex(rho.shape):
            mode, delay, k, j = idx
            writer.writerow([MODES[mode], delay, INDUCTANCES[k], *PAIRS[j], gap[idx], voltage[idx],
                             rho[idx], int(rho[idx] < 1), int(abs(gap[idx] - X0) <= BAND)])


def render(rho, gap, voltage):
    stable = rho < 1
    both = stable & (abs(gap - X0) <= BAND)
    print("controller     ms   stable   both   min rho   max rho    min x    max x    R-      R+      area (%)")
    tex = [r"% Generated by python verification/stability_map.py --write",
           r"\newcommand{\StabilityMap}{%",
           r"\begin{tikzpicture}[x=9.4mm,y=4.6mm,font=\footnotesize,inner sep=.65pt]",
           r"\node[anchor=east] at (-.65,7.3) {Delay (ms)};",
           r"\foreach \d in {0,...,12} \node at (\d,7.3) {$\d$};"]
    for mode, title in enumerate(MODES):
        top = 6.05 - 8.55 * mode
        tex += [rf"\begin{{scope}}[shift={{(0,{top:.2f})}}]",
                rf"\node[anchor=west,font=\small\bfseries] at (-.5,0) {{{title}}};",
                r"\node[anchor=east] at (-.65,0) {$L_0$ (mH)};",
                r"\node[anchor=east] at (12.5,0) {Maximum spectral radius};",
                r"\node[anchor=east] at (-.65,-6) {Stable};",
                r"\node[anchor=east] at (-.65,-7) {Both};"]
        for k, l in enumerate(INDUCTANCES):
            tex.append(rf"\node[anchor=east] at (-.65,{k-5}) {{{1000*l:.0f}}};")
        for d in DELAYS:
            key = mode, d
            n, good = stable[key].sum(), both[key].sum()
            p, b = law(mode == 1, d)
            lo, hi = resistance_band(p, b)
            print(f"{title:13} {d:3} {n:7} {good:6}  {rho[key].min():.6f}  {rho[key].max():.6f}"
                  f"  {gap[key].min()*1e3:7.4f}  {gap[key].max()*1e3:7.4f}  {lo:.5f} {hi:.5f}"
                  f"  {100*band_fraction(p, b):8.4f}")
            for k, value in enumerate(rho[key].max(axis=1)):
                hue = "navy" if value < 1 else "rust"
                shade = min(100, 12 + round(1500 * abs(value - 1)))
                ink = "white" if shade >= 74 else "black"
                tex.append(rf"\fill[{hue}!{shade}] ({d-.49:.2f},{k-5.48:.2f}) rectangle "
                           rf"++(.98,.96) node[pos=.5,text={ink}] {{{value:.3f}}};")
            tex.extend([rf"\node at ({d},-6) {{{n}}};", rf"\node at ({d},-7) {{{good}}};"])
        tex.append(r"\end{scope}")
    print(f"{rho.size} grid points, equilibrium drive {voltage.min():.6f} to {voltage.max():.6f} V, "
          f"nearest unit circle distance {np.min(abs(rho-1)):.3g}")
    return "\n".join(tex + [r"\end{tikzpicture}}", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate paper/stability.tex")
    parser.add_argument("--csv", type=Path, help="optionally export the full grid")
    args = parser.parse_args()
    validate()
    data = sweep()
    chart = render(*data)
    if args.csv:
        export(args.csv, *data)
    if args.write:
        ARTIFACT.write_text(chart, encoding="utf-8")
    if ARTIFACT.read_text(encoding="utf-8") != chart:
        raise SystemExit("Stale stability.tex. Inspect the results before using --write.")
    print("PASS  paper/stability.tex")
