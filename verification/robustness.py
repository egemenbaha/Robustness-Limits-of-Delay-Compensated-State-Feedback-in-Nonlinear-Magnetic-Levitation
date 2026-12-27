"""Reproduce the held-out comparison. See robustness.md for units and assumptions."""
from concurrent.futures import ThreadPoolExecutor
from ctypes import CDLL, c_int, c_void_p
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import os
import subprocess

import numpy as np
from scipy.linalg import solve_discrete_are
from scipy.signal import place_poles

from design import AD, BD, Q, RU, K, R, L_BASE, M
from estimated_mpc import PROCESS, C, SIGMA

HERE = Path(__file__).resolve().parent
N, P = 500, 12
COUNT, TRAIN = 12_000, 1024
NAMES = ["PID", "Observer LQR", "LQG", "MPC", "Delayed", "Replay", "Matched LQG"]
MODEL = np.r_[AD.ravel(), BD.ravel()]
FIELDS = "exit_ms settle_ms rms_mm heat_J peak_A final_mm bound_steps changed_moves kkt".split()


def scenarios(stream, count):
    """Independent PCG64 streams for plant, delay, ceiling and observation error."""
    children = np.random.SeedSequence(20261227, spawn_key=(stream,)).spawn(4)
    plant, delay, limit, noise = [np.random.Generator(np.random.PCG64(s)) for s in children]
    return np.column_stack((plant.uniform(.9, 1.1, (count, 3)) * [R, L_BASE, M],
                            delay.integers(0, 13, count), limit.choice([8, 10, 12], count),
                            noise.normal(0., SIGMA, (count, N))))


def observer(kind, parameter):
    if kind == 1:
        # Assign error poles of AD @ (I - l C), with an initial gap reading.
        poles = np.exp(-.001 * parameter * np.array([1., 1.4, 1.8]))
        injection = place_poles(AD.T, C[:, None], poles).gain_matrix.ravel()
        gain = np.linalg.solve(AD, injection)
        np.testing.assert_allclose(np.sort(np.linalg.eigvals(AD @ (np.eye(3)-np.outer(gain, C)))),
                                   np.sort(poles), atol=1e-8)
        return np.vstack((C, np.tile(gain, (N-1, 1))))
    cov = np.diag(np.square([.002, .01, .05]))
    gains = []
    for _ in range(N):
        gain = cov @ C / (C @ cov @ C + SIGMA**2)
        D = np.eye(3) - np.outer(gain, C)
        cov = AD @ (D @ cov @ D.T + np.outer(gain, gain)*SIGMA**2) @ AD.T + parameter**2 * PROCESS
        gains.append(gain)
    return np.array(gains)


def costs(position, effort):
    q = Q.copy()
    q[0, 0] *= position
    r = RU * effort
    terminal = solve_discrete_are(AD, BD, q, r)
    gain = np.linalg.solve(r + BD.T @ terminal @ BD, BD.T @ terminal @ AD)
    # e[k] = S e[0] + T a. Condense the cost in voltage deviations.
    hessian, cross = r.item()*np.eye(P), np.zeros((P, 3))
    S, T = np.eye(3), np.zeros((3, P))
    for j in range(P):
        S, T = AD @ S, AD @ T
        T[:, j] += BD[:, 0]
        weight = terminal if j == P-1 else q
        hessian += T.T @ weight @ T
        cross += T.T @ weight @ S
    policy = -np.linalg.solve(hessian, cross)
    np.testing.assert_allclose(policy[0], -gain[0], rtol=1e-9)
    np.linalg.cholesky(hessian)
    return gain.ravel(), policy, hessian


def controller(gain, gains=None, policy=None, hessian=None):
    if gains is None:
        return np.r_[np.ravel(gain), np.zeros(3*N + 3*P + P*P)]
    return np.concatenate([np.ravel(v) for v in (gain, gains, policy, hessian)]).astype(float)


def grids():
    pid = list(product([700, 775, 850, 950, 1050, 1200], [16, 20, 24, 28, 32, 36],
                       [125, 1000, 2500, 4000, 6000, 10000]))
    yield [(p, controller(p)) for p in pid]
    feedback = {v: costs(*v) for v in product([1, 4, 16, 64, 128, 256], [.25, .5, 1, 2, 4, 8])}
    for mode, scales in [(1, [60, 100, 150, 200, 260, 320]), (2, [.25, 1, 2, 4, 8, 16])]:
        gains = {s: observer(mode, s) for s in scales}
        options = [((*key, s), controller(Ki, obs, F, H))
                   for key, (Ki, F, H) in feedback.items() for s, obs in gains.items()]
        yield options
        if mode == 2:
            yield options


def compile_kernel(work):
    library = Path(work) / "simulate.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-fPIC",
                    "-shared", str(HERE / "simulate.cpp"), "-o", str(library)], check=True)
    lib = CDLL(str(library))
    lib.batch.argtypes = [c_int, c_int, c_void_p, c_void_p, c_void_p, c_int, c_void_p, c_void_p]
    lib.batch.restype = c_int
    return lib.batch


def run(kernel, mode, rows, cfg, steps=4, trace=False):
    rows = np.ascontiguousarray(rows, dtype=np.float64)
    cfg = np.ascontiguousarray(cfg, dtype=np.float64)
    if (rows.ndim != 2 or rows.shape[1] != N+5 or cfg.size != 3+3*N+3*P+P*P
            or not 0 <= mode <= 5 or steps < 1 or np.any((rows[:, 3] < 0) | (rows[:, 3] > 12))
            or np.any(rows[:, 3] != np.floor(rows[:, 3])) or np.any(rows[:, 4] < 6)
            or not np.isfinite(rows).all() or not np.isfinite(cfg).all()):
        raise ValueError("Invalid kernel input")
    out = np.empty((len(rows), len(FIELDS)))
    path = np.full((len(rows), N+1, 4), np.nan) if trace else None
    status = kernel(mode, len(rows), rows.ctypes.data, MODEL.ctypes.data, cfg.ctypes.data, steps,
                    out.ctypes.data, path.ctypes.data if trace else None)
    if status:
        raise ArithmeticError(f"Kernel error {status} in {NAMES[mode]}")
    return (out, path) if trace else out


def loss(results):
    """Shared ranking rule. Exits cannot benefit from a shortened trajectory."""
    return np.where(results[:, 0] > 0, 10., (results[:, 1] < 0) +
                    np.minimum(results[:, 2], 1.) + .5 * results[:, 6] / N).mean()


def tune(kernel, pool, cases):
    selected, alternative, records = [], [], []
    for mode, options in enumerate(grids()):
        def score(item):
            sample = run(kernel, mode, cases, item[1])
            return float(loss(sample)), int(np.sum(sample[:, 1] >= 0))
        scores = list(pool.map(score, options))
        j = min(range(len(options)), key=lambda k: scores[k][0])
        alt = min(range(len(options)), key=lambda k: (-scores[k][1], scores[k][0]))
        selected.append(options[j][1])
        alternative.append(options[alt][1])
        records.append(dict(name=NAMES[mode], primary=options[j][0], secondary=options[alt][0],
                            loss=round(scores[j][0], 6), candidates=len(options)))
        print(f"{NAMES[mode]:14s} {options[j][0]} loss {scores[j][0]:.6f}  "
              f"alternative {options[alt][0]}", flush=True)
    selected.extend([controller(K), controller(K), selected[3]])
    return selected, alternative, records


def simulate(kernel, pool, rows, selected, steps=4):
    chunks = np.array_split(rows, max(1, len(rows)//96))
    def batch(job):
        i, group = job
        return run(kernel, i if i != 6 else 2, group, selected[i], steps)
    partial = list(pool.map(batch, product(range(len(selected)), chunks)))
    return np.concatenate(partial).reshape(len(selected), len(rows), len(FIELDS))


def isolated(kernel, pool, rows, selected):
    """Same delay, sensor noise and voltage in each rerun, only one uncertain parameter."""
    out = []
    for j in (None, 0, 1, 2):
        subset = rows.copy()
        subset[:, :3] = [R, L_BASE, M]
        if j is not None:
            subset[:, j] = rows[:, j]
        chunks = np.array_split(subset, 96)
        out.append(np.concatenate(list(pool.map(lambda x: run(kernel, 5, x, selected[5]), chunks))))
    return out


if __name__ == "__main__":
    from report import render
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--write", action="store_true", help="update checked-in summaries and figures")
    parser.add_argument("--csv", type=Path, help="directory for scenario outcomes and alternate tuning")
    args = parser.parse_args()
    with TemporaryDirectory() as work, ThreadPoolExecutor(args.workers) as pool:
        kernel = compile_kernel(work)
        selected, alt, records = tune(kernel, pool, scenarios(2, TRAIN))
        rows = scenarios(3, COUNT)
        primary = simulate(kernel, pool, rows, selected)
        other = simulate(kernel, pool, rows, alt)
        finer = simulate(kernel, pool, rows, selected, steps=8)
        controls = isolated(kernel, pool, rows, selected)
        render(rows, primary, other, finer, controls, records, args.write, args.csv)
