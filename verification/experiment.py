"""Check the shared mechanical force law on two external bench recordings.

Run python verification/experiment.py PATH_TO_DATA_DIRECTORY. See experiment.md
for source, choice of windows, derivation and interpretation. No network access.
"""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.io import loadmat

# Upstream MagLevInit2.m parameters, not the simulator's illustrative values.
MASS = 0.068  # kg
G = 9.79  # m/s^2
C = 8.5e-5 / 2  # N m^2 / A^2
ALTERNATIVE_C = 6.5308e-5 / 2  # Commented candidate in MagLevInit2.m
HZ = 1000
RECORDINGS = {
    "MagLevExpSinmat.mat": "8d880230076a12998ee207b7b686d4ae4acbe0a7a0c3da3d74c361a8fd9d8740",
    "MagLevExpmat2.mat": "35b7605edfe55025dcf8d277463af55986690e27de378c59c308fe639ab11df2",
}


def read_recording(path):
    if sha256(path.read_bytes()).hexdigest() != RECORDINGS[path.name]:
        raise ValueError(f"{path.name} differs from the upstream revision documented in experiment.md")
    data = loadmat(path, variable_names=["maglevexp"])["maglevexp"]
    if data.shape[0] != 8 or not np.isfinite(data).all():
        raise ValueError("Expected eight finite rows in maglevexp")
    time, gap, current = data[[0, 1, 3]]
    if not np.allclose(time, np.arange(time.size) / HZ, rtol=0, atol=1e-10):
        raise ValueError("Expected 1 ms samples starting at zero")
    return gap, current


def window_means(gap, current):
    """Estimate <x''> by parts, avoiding pointwise second differences."""
    # For one-second windows, w=sin²(pi*t) and w''=2*pi²*cos(2*pi*t).
    t = np.arange(HZ + 1) / HZ
    weight = np.sin(np.pi * t) ** 2
    curvature = 2 * np.pi**2 * np.cos(2 * np.pi * t)
    norm = np.trapezoid(weight, x=t)
    measured = np.trapezoid(gap * curvature, x=t, axis=-1) / norm
    ratio = np.trapezoid((current / gap) ** 2 * weight, x=t, axis=-1) / norm
    return measured, ratio


def summarize(gap, current, trim):
    stop = (gap.size - 1) // HZ - trim
    if stop <= trim:
        raise ValueError("Recording too short for this trim")
    # Adjacent trapezoidal integrals share their boundary sample.
    indices = HZ * np.arange(trim, stop)[:, None] + np.arange(HZ + 1)
    x, i = gap[indices], current[indices]
    if np.any((x <= 0) | (x >= 0.014)):
        raise ValueError("A retained position reached a recording limit")
    acceleration, ratio = window_means(x, i)
    residual = G - C * ratio / MASS - acceleration
    effective_c = MASS * (G - acceleration) / ratio
    print(f"  {trim}–{stop} s, {len(indices)} windows, gap {x.min()*1e3:.3f}–{x.max()*1e3:.3f} mm")
    print(f"  mean signed residual {residual.mean():+.5f} m/s², "
          f"RMS {np.sqrt(np.mean(residual**2)):.5f} m/s²")
    q1, median, q3 = np.percentile(effective_c, [25, 50, 75])
    print(f"  median effective C {median:.5e} N m²/A² (quartiles {q1:.5e}, {q3:.5e})")
    print(f"  effective C range {effective_c.min():.6e} to {effective_c.max():.6e} N m²/A²")
    alternative = G - ALTERNATIVE_C * ratio / MASS - acceleration
    print(f"  mean with alternative K_m = {2*ALTERNATIVE_C:g}: {alternative.mean():+.6f} m/s²")
    print(f"  RMS weighted acceleration {np.sqrt(np.mean(acceleration**2)):.6f} m/s²")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Local directory containing both original MAT files")
    args = parser.parse_args()
    for name in RECORDINGS:
        gap, current = read_recording(args.directory / name)
        print(f"{name} ({gap.size} samples)")
        for trim in (20, 25):
            summarize(gap, current, trim)


if __name__ == "__main__":
    main()
