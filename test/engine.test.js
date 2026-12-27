'use strict';

const test = require('node:test');
const assert = require('node:assert/strict');
const { simulate, PID } = require('../engine.js');
const { Ad, Bd, K } = require('../verification/design.js');
const modes = ['lqr', 'predict', 'pid', 'open'];

function close(actual, expected, tolerance = 1e-10) {
  assert.ok(Math.abs(actual - expected) <= tolerance, actual + ' vs ' + expected);
}

test('the 10 mm equilibrium dissipates 6 W and remains at rest', () => {
  for (const mode of modes) {
    const run = simulate({ mode, offset: 0, delay: 30 });
    assert.equal(run.exit, false);
    assert.equal(run.samples.length, 501);
    assert.equal(run.settling, 0);
    assert.equal(run.clipped, 0);
    // A locally unstable loop at 30 ms amplifies even force-law roundoff.
    close(run.energy, 3, 1e-8);
    close(run.rms, 0, 1e-8);
    close(run.peakCurrent, 1, 1e-8);
    close(run.samples.at(-1).u, 6, 1e-8);
  }
});

test('open loop diverges in both directions and reports the first out-of-range substep', () => {
  for (const offset of [-1, 1]) {
    const run = simulate({ mode: 'open', offset });
    const s = run.samples;
    assert.equal(run.exit, true);
    assert.equal(run.settling, null);
    assert.equal(s.at(-1).t, offset > 0 ? 79.5 : 54.5);
    assert.ok(offset > 0 ? s.at(-1).x >= 20 : s.at(-1).x <= 1);
    assert.ok(s.slice(0, -1).every(row => row.x > 1 && row.x < 20));
    assert.ok(s.every(row => row.u === 6));
    const sum = s.reduce((acc, row) => acc + (row.x - 10) ** 2, 0);
    close(run.rms, Math.sqrt(sum / s.length));
  }
});

test('the voltage stays at bias until the first delayed state arrives', () => {
  const lag = simulate({ delay: 10 }).samples;
  const open = simulate({ mode: 'open' }).samples;
  assert.deepEqual(lag.slice(0, 10), open.slice(0, 10));
  close(lag[10].x, open[10].x);
  close(lag[10].u, 6 - K[0] * 0.001);
  assert.ok(lag[10].x > lag[0].x);
});

test('the reported settling time begins the final 50 ms or longer in-band segment', () => {
  for (const [mode, delay, expected] of [
    ['lqr', 0, 67], ['lqr', 5, 192], ['lqr', 6, null],
    ['predict', 6, 75], ['predict', 20, 92], ['pid', 0, 116],
  ]) {
    const { samples, exit, settling } = simulate({ mode, delay });
    assert.equal(exit, false);
    assert.equal(settling, expected);
    const last = samples.findLastIndex(row => Math.abs(row.x - 10) > 0.05);
    assert.equal(settling, last >= 450 ? null : last + 1);
  }
});

test('at zero delay the predictor is exactly LQR, even with noisy measurements', () => {
  const opts = { offset: 2, limit: 9, noise: 32, seed: 0 };
  assert.deepEqual(simulate({ ...opts, mode: 'predict' }), simulate(opts));
});

test('the predictor replays the clipped command over the elapsed interval', () => {
  const s = simulate({ mode: 'predict', delay: 1, limit: 7 }).samples;
  const n = s.findIndex((row, j) => j > 1 && row.u < 7 && s[j - 1].u === 7);
  assert.ok(n > 1);
  const old = s[n - 1];
  const state = [old.x * 0.001 - 0.010, old.v, old.i - 1];
  const predicted = Ad.map((row, j) =>
    row.reduce((sum, a, k) => sum + a * state[k], Bd[j] * (old.u - 6)));
  close(s[n].u, K.reduce((u, gain, j) => u - gain * predicted[j], 6));
});

test('PID initializes the derivative at zero and freezes its integral during saturation', () => {
  const first = simulate({ mode: 'pid', delay: 4 }).samples[4];
  close(first.u, 6 + 1200 * 0.001 + 125 * 1e-6);
  const { samples, clipped } = simulate({ mode: 'pid', limit: 7 });
  const n = samples.findIndex(row => row.u < 7);
  assert.equal(clipped, n);
  assert.ok(n > 0);
  const error = j => (samples[j].x - 10) / 1000;
  let d = 0;
  for (let j = 1; j <= n; j++) d = 0.5 * d + 500 * (error(j) - error(j - 1));
  assert.ok(samples.slice(0, n).every(row => row.x > 10));
  close(samples[n].u, 6 + (PID.kp + 0.001 * PID.ki) * error(n) + PID.kd * d);
});

test('a seeded position sensor is repeatable and never corrupts the physical initial state', () => {
  const opts = { noise: 50, seed: 0 };
  const full = simulate(opts);
  assert.deepEqual(simulate(opts), full);
  const other = simulate({ ...opts, seed: 1 });
  assert.notEqual(full.samples[0].u, other.samples[0].u);
  close(full.samples[0].x, 11);
  assert.deepEqual(simulate({ ...opts, mode: 'open' }), simulate({ mode: 'open' }));
});

test('electrical work balances heat plus the change in mechanical and magnetic energy', () => {
  const inductance = x => 0.040 + 2 * 4.905e-5 / (0.001 * x);
  const stored = ({ x, v, i }) =>
    0.5 * 0.050 * v ** 2 - 0.050 * 9.81 * x * 0.001 + 0.5 * inductance(x) * i ** 2;
  const slope = ({ x, v, i }, u) =>
    (u - 6 * i + 2 * 4.905e-5 * i * v / (x * 0.001) ** 2) / inductance(x);

  for (const opts of [{ mode: 'predict', delay: 10 }, { mode: 'pid', limit: 7 }, { offset: -3 }]) {
    const { samples, energy } = simulate(opts);
    let work = 0;
    for (let j = 1; j < samples.length; j++) {
      const a = samples[j - 1], b = samples[j], h = (b.t - a.t) * 0.001;
      // Integrate a cubic Hermite approximation of i(t) at fixed u over one tick.
      const charge = h * ((a.i + b.i) / 2 + h * (slope(a, a.u) - slope(b, a.u)) / 12);
      work += a.u * charge;
    }
    close(work, stored(samples.at(-1)) - stored(samples[0]) + energy, 1e-7);
  }
});

test('all supported delay values at corner settings give finite, bounded traces', () => {
  for (const mode of modes) for (let delay = 0; delay <= 30; delay++) {
    for (const offset of [-3, 3]) for (const limit of [7, 18]) {
      const run = simulate({ mode, delay, offset, limit, noise: 50, seed: 0xffffffff });
      assert.ok([run.rms, run.energy, run.peakCurrent].every(Number.isFinite));
      assert.ok(run.clipped >= 0 && run.clipped < run.samples.length);
      assert.ok(run.samples.every(({ t, x, v, i, u }) =>
        [t, x, v, i, u].every(Number.isFinite) && u >= 0 && u <= limit && i >= 0 && i <= run.peakCurrent));
    }
  }
});

test('malformed or out-of-domain options fail before simulation', () => {
  for (const opts of [
    { mode: 'unknown' }, { delay: -1 }, { delay: 31 }, { delay: 1.1 },
    { offset: -3.1 }, { offset: NaN }, { limit: 6 }, { limit: '12' },
    { noise: -1 }, { noise: Infinity }, { seed: -1 }, { seed: 2 ** 32 },
  ]) assert.throws(() => simulate(opts), RangeError);
});
