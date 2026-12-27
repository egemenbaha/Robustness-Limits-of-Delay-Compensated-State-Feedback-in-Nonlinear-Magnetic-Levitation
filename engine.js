'use strict';

(function load(factory) {
  if (typeof module !== 'undefined' && module.exports) {
    module.exports = factory(require('./verification/design.js'));
  } else {
    window.Maglev = factory(window.MaglevDesign);
  }
})(function engine({ K, Ad, Bd }) {
  // SI throughout the model. The public trace uses millimetres and milliseconds.
  const M = 0.050, G = 9.81, C = 4.905e-5, R = 6, L0 = 0.040;
  const X0 = 0.010, I0 = 1, U0 = R * I0;
  const H = 0.001, SUBSTEPS = 4, HORIZON = 500;
  const PID = Object.freeze({ kp: 1200, kd: 30, ki: 125, alpha: 0.5 });

  // x grows downwards. u = Ri + d(Li)/dt with L = L0 + 2C/x.
  // Accumulate resistive heat as a fourth state to use the same RK4 quadrature.
  function rates([x, v, i], u) {
    const a = G - C * (i / x) ** 2 / M;
    const di = (u - R * i + 2 * C * i * v / (x * x)) / (L0 + 2 * C / x);
    return [v, a, di, R * i * i];
  }

  function add(z, slope, dt) {
    return [z[0] + dt * slope[0], z[1] + dt * slope[1], z[2] + dt * slope[2]];
  }

  function integrate(z, u) {
    const dt = H / SUBSTEPS;
    const a = rates(z, u);
    const b = rates(add(z, a, dt / 2), u);
    const c = rates(add(z, b, dt / 2), u);
    const d = rates(add(z, c, dt), u);
    for (let j = 0; j < 4; j++) {
      z[j] += dt * (a[j] + 2 * b[j] + 2 * c[j] + d[j]) / 6;
    }
  }

  // Local random stream per run. Mid-bin uniforms exclude log(0), including seed 0.
  function gaussian(seed) {
    function uniform() {
      seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
      return (seed + 0.5) / 4294967296;
    }
    return () => Math.sqrt(-2 * Math.log(uniform())) * Math.cos(2 * Math.PI * uniform());
  }

  function positionPID(limit) {
    let previous, derivative = 0, integral = 0;
    return function command(error) {
      // The first observation initializes the differentiator without an impulse.
      if (previous !== undefined) {
        derivative = PID.alpha * derivative + (1 - PID.alpha) * (error - previous) / H;
      }
      previous = error;
      const proposed = integral + H * error;
      const raw = U0 + PID.kp * error + PID.kd * derivative + PID.ki * proposed;
      const windsUp = (raw > limit && error > 0) || (raw < 0 && error < 0);
      if (!windsUp) integral = proposed;
      return raw;
    };
  }

  function dot(a, b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  }

  // Replay only applied voltages up to the current tick. The plant is nonlinear,
  // but the predictor uses a linearized zero-order-hold model in deviation form.
  function predict(state, samples, first) {
    for (let j = first; j < samples.length; j++) {
      const du = samples[j].u - U0;
      state = [
        dot(Ad[0], state) + Bd[0] * du,
        dot(Ad[1], state) + Bd[1] * du,
        dot(Ad[2], state) + Bd[2] * du,
      ];
    }
    return state;
  }

  function check(name, value, low, high, integer = false) {
    if (!Number.isFinite(value) || value < low || value > high || (integer && !Number.isInteger(value))) {
      throw new RangeError(name + ' must be ' + (integer ? 'an integer ' : '') + 'in [' + low + ', ' + high + ']');
    }
  }

  /**
   * offset in mm from a 10 mm gap, delay in whole ms, limit in V,
   * noise in micrometres (position standard deviation), seed unsigned 32-bit.
   * Each sample holds the true state and the command for the next interval.
   * A terminal sample outside the model range retains the last applied voltage.
   */
  function simulate({ mode = 'lqr', delay = 0, offset = 1, limit = 12, noise = 0, seed = 42 } = {}) {
    if (!['lqr', 'predict', 'pid', 'open'].includes(mode)) throw new RangeError('Unknown mode');
    check('delay', delay, 0, 30, true);
    check('offset', offset, -3, 3);
    check('limit', limit, 7, 18);
    check('noise', noise, 0, 50);
    check('seed', seed, 0, 0xffffffff, true);

    const z = [X0 + 0.001 * offset, 0, I0, 0];
    const normal = gaussian(seed), pid = positionPID(limit);
    const samples = [], readings = [];
    let clipped = 0, peakCurrent = I0, firstInBand = 0, sumSquares = 0;

    function record(t, u) {
      const x = 1000 * z[0];
      samples.push({ t, x, v: z[1], i: z[2], u });
      const error = x - 1000 * X0;
      sumSquares += error * error;
      if (Math.abs(error) > 0.05) firstInBand = t + 1;
    }

    function result(exit) {
      // Require a continuous final segment of at least 50 ms of in-band samples.
      const settling = !exit && HORIZON - firstInBand >= 50 ? firstInBand : null;
      const rms = Math.sqrt(sumSquares / samples.length);
      return { samples, exit, settling, rms, energy: z[3], peakCurrent, clipped };
    }

    for (let n = 0; n <= HORIZON; n++) {
      const dx = z[0] - X0 + (noise ? noise * 1e-6 * normal() : 0);
      readings.push([dx, z[1], z[2] - I0]);
      // Before the first measurement arrives the magnet holds its nominal bias.
      let raw = U0;
      if (mode !== 'open' && n >= delay) {
        const measured = readings[n - delay];
        if (mode === 'pid') {
          raw = pid(measured[0]);
        } else {
          const state = mode === 'predict' ? predict(measured, samples, n - delay) : measured;
          raw = U0 - dot(K, state);
        }
      }
      const u = Math.max(0, Math.min(limit, raw));
      record(n, u);
      if (n === HORIZON) break;
      if (u !== raw) clipped++;
      for (let j = 1; j <= SUBSTEPS; j++) {
        integrate(z, u);
        peakCurrent = Math.max(peakCurrent, Math.abs(z[2]));
        if (z[0] <= 0.001 || z[0] >= 0.020) {
          record(n + j / SUBSTEPS, u);
          return result(true);
        }
      }
    }
    return result(false);
  }

  return { simulate, PID };
});
