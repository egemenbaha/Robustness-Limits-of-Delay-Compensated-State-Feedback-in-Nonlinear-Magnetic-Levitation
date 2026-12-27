'use strict';

// Reproduce the four table rows with: node verification/sensitivity.js
// Reusing seeds 0–99 pairs each controller with the same position noise.
// At zero noise these are 100 copies of the deterministic baseline.
// Median RMS is conditional on completing 500 ms. Settling counts use all
// 100 releases, including any early exits as failures. Timing is console-only.
const { writeFileSync } = require('node:fs');
const { join } = require('node:path');
const { simulate } = require('../engine.js');

const conditions = { delay: 6, offset: 1, limit: 12 };
const modes = ['lqr', 'predict', 'pid'];
const levels = [0, 10, 25, 50]; // Gaussian position standard deviation, µm
const trials = 100;

function median(values) {
  if (!values.length) return null;
  const sorted = values.slice().sort((a, b) => a - b);
  const mid = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2;
}

function cell(mode, noise) {
  const complete = [];
  const secondHalf = [];
  const exits = [];
  let settled = 0;
  for (let seed = 0; seed < trials; seed++) {
    const run = simulate({ ...conditions, mode, noise, seed });
    if (run.exit) {
      exits.push(seed);
      continue;
    }
    if (!Number.isFinite(run.rms) || run.samples.at(-1).t !== 500) {
      throw new Error('Invalid full trace for ' + JSON.stringify({ mode, noise, seed }));
    }
    complete.push(run.rms);
    // Same 10 mm target, omitting the first 250 ms of the release.
    const late = run.samples.filter(row => row.t >= 250);
    secondHalf.push(1000 * Math.sqrt(late.reduce((s, row) => s + (row.x - 10) ** 2, 0) / late.length));
    if (run.settling !== null) settled++;
  }
  const rms = median(complete);
  const lateRms = median(secondHalf);
  const value = rms === null ? 'unavailable' : rms.toFixed(8) + ' mm';
  console.log(noise + ' µm, ' + mode + ': median RMS ' + value +
    ', 250–500 ms RMS ' + (lateRms === null ? 'unavailable' : lateRms.toFixed(5) + ' µm') +
    ', settled ' + settled + '/' + trials + ', exits ' + exits.length +
    (exits.length ? ' at seeds ' + exits.join(', ') : ''));
  return (rms === null ? '--' : rms.toFixed(3)) + ' (' + settled + ')';
}

console.time('Sensitivity sweep');
const rows = levels.map(noise =>
  [noise, ...modes.map(mode => cell(mode, noise))].join(' & ') + ' \\\\'
);
writeFileSync(join(__dirname, '../paper/sensitivity.tex'), rows.join('\n') + '\n');
console.timeEnd('Sensitivity sweep');
