"""Run the default Maglev Lab study in a fresh Python process."""

import matplotlib
matplotlib.use('Agg')

# **Compute budget** · Select standard CPU and keep High-RAM off before connecting. The check below stops work if it detects an accelerator. It cannot control billing. No Drive mount or network download is needed.

import os, platform, sys, json, time, importlib.metadata as meta
from pathlib import Path
from datetime import datetime, timezone

ALLOW_CUDA = False  # This notebook is CPU-only.
_EPDS_ACTIVE = False
_EPDS_TPU = any(os.getenv(k) for k in ('COLAB_TPU_ADDR', 'TPU_NAME', 'TPU_WORKER_ID', 'TPU_ACCELERATOR_TYPE')) or any(Path('/dev').glob('accel[0-9]*')) or Path('/dev/vfio/0').exists()
_EPDS_GPU = (os.getenv('COLAB_GPU', '0').strip().lower() not in ('', '0', 'false', 'none')
             or Path('/dev/nvidia0').exists() or Path('/proc/driver/nvidia/gpus').exists())
if not __debug__:
    raise RuntimeError('Restart Python without -O so validation checks remain active.')
if _EPDS_TPU or _EPDS_GPU:
    raise RuntimeError('Disconnect this accelerator runtime and choose standard CPU before running.')
_EPDS_ACTIVE = True
_EPDS_RESULTS = {}
_EPDS_ENV = dict(python=platform.python_version(), machine=platform.machine(),
                 runtime='Colab' if 'google.colab' in sys.modules or 'COLAB_RELEASE_TAG' in os.environ else 'local',
                 started_utc=datetime.now(timezone.utc).isoformat(),
                 versions={p:meta.version(p) for p in ('numpy','scipy','matplotlib')})
print('EPDS  |  Standard CPU checks' if not ALLOW_CUDA else 'EPDS  |  CUDA enabled for the large oscillator run')
print(_EPDS_ENV)

def _epds_check(name):
    if not _EPDS_ACTIVE or name != _current:
        raise RuntimeError('Run the setup cell and the relevant project in order.')

def _epds_record(name, results, steps, digest):
    _epds_check(name)
    if _done != list(range(steps)) or not isinstance(results,dict) or not results:
        raise RuntimeError('Incomplete run. Use Run all from the start.')
    item = dict(checks='PASS', elapsed_s=round(time.perf_counter()-_start,5),
                source_sha256_at_build=digest, metrics=results)
    _EPDS_RESULTS[name] = json.loads(json.dumps(item, allow_nan=False))
    print(f"{name}  ·  PASS  ·  {item['elapsed_s']:.3f} s")

# 1. Balance weight and design a regulator

_current = 'MaglevLab'
_done, RESULTS, _start = [], None, time.perf_counter()
_epds_check('MaglevLab')
from time import perf_counter
import numpy as np
from scipy.linalg import expm, solve_discrete_are
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from contextlib import nullcontext
try:
    from threadpoolctl import threadpool_limits
except ImportError:
    threadpool_limits = lambda **kwargs: nullcontext()

SOURCE_COMMIT = '8e0991f67de36ceca570b6cd68ff907fe5785ad0'
m0, g, k = 0.050, 9.81, 4.905e-5   # kg, m/s², N m²/A²
R0, L0, x0, h = 6.0, 0.040, 0.010, 0.001  # Ω, H, m, s
i0 = x0 * np.sqrt(m0*g/k)
u0 = R0*i0
z0 = np.array([x0, 0., i0])
band = 0.05e-3  # m

def hold(x, i, r, ell):
    # The last coordinate stores the constant voltage deviation.
    L = ell + 2*k/x
    J = np.zeros(np.shape(x) + (4, 4))
    J[..., 0, 1] = 1.
    J[..., 1, 0], J[..., 1, 2] = 2*g/x, -2*g/i
    J[..., 2, 1] = 2*k*i/(x**2*L)
    J[..., 2, 2], J[..., 2, 3] = -r/L, 1/L
    return expm(h*J)[..., :3, :]

D = hold(x0, i0, R0, L0)
A, B = D[:, :3], D[:, 3:]
Q, W = np.diag([1e6, 100., 25.]), np.array([[1/9]])
P = solve_discrete_are(A, B, Q, W)
K = np.linalg.solve(W + B.T@P@B, B.T@P@A)[0]
np.testing.assert_allclose([i0, u0], [1., 6.], atol=1e-12, rtol=0)
np.testing.assert_allclose(K, [-4869.98847, -95.99830, 13.60542], atol=6e-6, rtol=0)
print(f"Equilibrium at {1e3*x0:.2f} mm, {i0:.3f} A, {u0:.3f} V")
print("Nominal gain K =", K.round(5))
_done.append(0)

# 2. Compare two ways of using a delayed measurement

_epds_check('MaglevLab')
def gains(d, replay):
    p, b = K.copy(), np.zeros(d)
    if replay:
        for j in reversed(range(d)):
            b[j] = p @ B[:, 0]
            p = p @ A
    return p, b

def equilibrium(r, m, p, b):
    alpha = np.sqrt(m*g/k)
    coeff = 1 + b.sum()
    x = (coeff*u0 + p@z0) / (coeff*r*alpha + p[0] + p[2]*alpha)
    i = alpha*x
    u = r*i
    assert np.all((x > .001) & (x < .020) & (u > 0) & (u < 12))
    np.testing.assert_allclose(coeff*(u-u0)+p[0]*(x-x0)+p[2]*(i-i0), 0., atol=1e-11)
    return x, i, u

def transition(F, p, b):
    d = len(b)
    if d == 0:
        return F[..., :3] - F[..., 3:] * p
    T = np.zeros(F.shape[:-2] + (3+d, 3+d))
    T[..., :3, :4] = F
    T[..., 3:-1, 4:] = np.eye(d-1)
    T[..., -1, :3], T[..., -1, 3:] = -p, -b
    return T

def radius(T):
    return np.abs(np.linalg.eigvals(T)).max(axis=-1)

delays = np.arange(13)
nominal = np.array([[radius(transition(D, *gains(d, mode))) for d in delays]
                    for mode in (False, True)])
np.testing.assert_allclose(nominal[0, 5:7], [0.99446807384, 1.01449283672], atol=1e-9, rtol=0)
np.testing.assert_allclose(nominal[1], nominal[0, 0], atol=1e-10, rtol=0)
for d in [5, 6]:
    print(f"{d} ms   delayed LQR ρ = {nominal[0,d]:.8f}   predictor ρ = {nominal[1,d]:.8f}")
_done.append(1)

# 3. Test 2,205 plants at each delay

_epds_check('MaglevLab')
r_axis = R0*np.arange(90, 111)/100
m_axis = m0*np.arange(90, 111)/100
l_axis = L0*np.arange(90, 111, 5)/100
r, mass, ell = [v.ravel() for v in np.meshgrid(r_axis, m_axis, l_axis, indexing="ij")]

def sweep():
    rho = np.empty((2, len(delays), len(r)))
    gaps = np.empty_like(rho)
    x_base, i_base, _ = equilibrium(r, mass, *gains(0, False))
    F_base = hold(x_base, i_base, r, ell)
    for mode in (0, 1):
        for d in delays:
            p, b = gains(d, mode)
            x, F = x_base, F_base
            if mode and d:
                x, i, _ = equilibrium(r, mass, p, b)
                F = hold(x, i, r, ell)
            rho[mode,d] = radius(transition(F, p, b))
            gaps[mode,d] = x
    return rho, gaps

with threadpool_limits(limits=1, user_api="blas"):
    started = perf_counter()
    rho, gaps = sweep()
    elapsed = perf_counter() - started
assert rho.size == 57330 and np.isfinite(rho).all()
assert np.abs(rho-1).min() > 1e-9 and np.abs(np.abs(gaps-x0)-band).min() > 1e-12
stable = rho < 1
accurate = np.abs(gaps-x0) <= band
counts = stable.sum(axis=-1)
both = (stable & accurate).sum(axis=-1)
# Reference counts from the versioned paper figure, used only after the sweep.
np.testing.assert_array_equal(counts[0], [2205]*5 + [1680, 6] + [0]*6)
np.testing.assert_array_equal(counts[1], [2205]*13)
np.testing.assert_array_equal(both[0], [320]*5 + [263] + [0]*7)
np.testing.assert_array_equal(both[1], [320,290,260,230,210,185,160,125,120,145,140,115,105])
print(f"{rho.size:,} cases in {elapsed:.3f} s (sweep only)")
print("Delay     Delayed LQR        Predictor")
print("          Stable  Both       Stable  Both")
for d in (0, 4, 5, 6, 12):
    print(f"{d:>2} ms     {counts[0,d]:>5} {both[0,d]:>5}        {counts[1,d]:>5} {both[1,d]:>5}")
print("Both = locally stable and within 0.05 mm of the target.")
_done.append(2)

# 4. Locate the change in stability and the accuracy band

_epds_check('MaglevLab')
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.8, 4.6), layout="constrained")
for j, label, colour in [(0, "Delayed LQR", "#aa4220"), (1, "Predictor", "#18598c")]:
    ax.plot(delays, nominal[j], "o-", color=colour, ms=4, label=label)
    ax.plot(delays, rho[j].max(axis=1), "--", color=colour, lw=1.6, label=label+" · grid max")
ax.axhline(1, color="#303747", lw=1)
ax.set(title="Local stability boundary", xlabel="Feedback delay (ms)", ylabel="Spectral radius")
ax.set_xticks(delays[::2])
ax.legend(frameon=False, loc="upper left", fontsize=8, ncol=2)
ax.set_ylim(.935, max(1.11, rho.max()+.04))
s = np.arange(0, r.size, len(l_axis))
err = (gaps[1,6,s]-x0)*1000
lim = np.max(np.abs(err))
points = bx.scatter(r[s], 1e3*mass[s], c=err, cmap="RdBu_r", vmin=-lim, vmax=lim, s=48, marker="s")
ok = s[accurate[1,6,s]]
bx.scatter(r[ok], 1e3*mass[ok], facecolors="none", edgecolors="#111827", s=54, linewidths=1.1)
bx.set(title=f"Predictor at 6 ms · {len(ok)} of {len(s)} pairs in band",
       xlabel="Coil resistance (Ω)", ylabel="Sphere mass (g)")
fig.colorbar(points, ax=bx, label="Equilibrium gap error (mm)")
plt.savefig('MaglevLab-figure.png', dpi=160, bbox_inches='tight')
plt.close('all')
_done.append(3)

# 5. Check the closest pole independently

_epds_check('MaglevLab')
def verify_case(mode, d, j):
    R, M, Lb = r[j], mass[j], ell[j]
    p, b = gains(d, mode)
    x, i, u = equilibrium(R, M, p, b)
    center = np.r_[x, 0., i, np.full(d, u-u0)]

    def tick(w):
        e = w[:3] - z0
        if mode:
            for a in w[3:]:
                e = A@e + B[:, 0]*a
        command = np.clip(u0-K@e, 0., 12.)-u0
        drive = u0+(w[3] if d else command)

        def rhs(t, y):
            gap, speed, flux = y
            current = flux/(Lb+2*k/gap)
            return [speed, g-k*(current/gap)**2/M, drive-R*current]

        y0 = [w[0], w[1], w[2]*(Lb+2*k/w[0])]
        sol = solve_ivp(rhs, [0, h], y0, method="DOP853", rtol=1e-12, atol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        gap, speed, flux = sol.y[:, -1]
        z = np.array([gap, speed, flux/(Lb+2*k/gap)])
        return np.r_[z, w[4:], command] if d else z

    np.testing.assert_allclose(tick(center), center, rtol=0, atol=1e-11)
    steps = np.r_[1e-8, 1e-6, 1e-6, np.full(d, 1e-5)]
    J = np.column_stack([(tick(center+v)-tick(center-v))/(2*s)
                         for v,s in zip(np.diag(steps), steps)])
    analytic = transition(hold(x, i, R, Lb), p, b)
    np.testing.assert_allclose(J, analytic, rtol=1e-6, atol=1e-8)
    independent = radius(J)
    target = rho[mode,d,j]
    np.testing.assert_allclose(independent, target, atol=1e-8, rtol=0)
    assert (independent < 1) == (target < 1)
    print(f"{['Delayed LQR','Predictor'][mode]} · {d} ms · {R:.2f} Ω · {M*1e3:g} g · {Lb*1e3:g} mH")
    print(f"Linear ρ = {target:.10f}    Nonlinear finite difference ρ = {independent:.10f}")
    return float(abs(target-independent))

idx = np.unravel_index(np.argmin(abs(rho-1)), rho.shape)
errors = [verify_case(*idx), verify_case(1, 6, 0)]
RESULTS = {
    "source_commit": SOURCE_COMMIT,
    "grid_cases": int(rho.size),
    "nominal_delayed_rho_5ms": float(nominal[0,5]),
    "nominal_delayed_rho_6ms": float(nominal[0,6]),
    "predictor_stable_6ms": int(counts[1,6]),
    "predictor_stable_and_accurate_6ms": int(both[1,6]),
    "delayed_stable_6ms": int(counts[0,6]),
    "closest_radius": float(rho[idx]),
    "max_abs_radius_error_across_two_checks": max(errors),
    "sweep_seconds": float(elapsed),
}
print("PASS · all 52 count comparisons and both nonlinear derivative checks.")
_done.append(4)

# Interpretation

_epds_record('MaglevLab', RESULTS, 5, '2092417f3eee0eded27fab30eb402b8dea95097e94285bb6378bd5136a12d4da')

# Run record

expected_projects = ['MaglevLab']
if list(_EPDS_RESULTS) != expected_projects:
    raise RuntimeError('Project checks are missing. Review earlier cells.')
report = dict(environment=_EPDS_ENV, projects=_EPDS_RESULTS)
target = Path('MaglevLab-validation.json')
target.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
for key, item in _EPDS_RESULTS.items():
    print(f"{key:17} {item['checks']}   {item['elapsed_s']:8.3f} s")
print('Validation record saved to',target)
