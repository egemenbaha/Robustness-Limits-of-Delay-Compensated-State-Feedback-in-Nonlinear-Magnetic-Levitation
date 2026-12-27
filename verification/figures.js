'use strict';

// Generate self-contained TikZ pictures in millimetres. No TeX plotting library
// is required beyond TikZ. Keep all physical parameters in the engine.
const fs = require('node:fs');
const path = require('node:path');
const { radii } = require('./design.js');
const { simulate } = require('../engine.js');

const tex = String.raw;
const point = (x, y) => '(' + Number(x.toFixed(3)) + ',' + Number(y.toFixed(3)) + ')';

function axes(name, xmax, ymin, ymax, xticks, yticks, decimals, xlabel, ylabel) {
  const x = t => 16 + 127 * t / xmax;
  const y = v => 11 + 41 * (v - ymin) / (ymax - ymin);
  const lines = [tex`\newcommand{${'\\' + name}}{%
\begin{tikzpicture}[x=1mm,y=1mm,font=\small,inner sep=0pt,outer sep=0pt,
  gridline/.style={draw=black!13,line width=.32pt},
  tick/.style={font=\footnotesize,text=black!80},
  base/.style={line cap=round,line join=round,line width=.95pt},
  plain/.style={base,draw=mfNavy},
  lagged/.style={base,draw=mfCopper,dash pattern=on 3.8pt off 1.6pt},
  compensated/.style={base,draw=black,dash pattern=on 5pt off 2pt on .5pt off 2pt}]
  \path[use as bounding box] (0,0) rectangle (147,55);
  \node[rotate=90] at (2.1,31.5) {${ylabel}};
  \node at (79.5,2.2) {${xlabel}};`];
  for (const t of xticks) {
    lines.push(tex`  \draw[gridline] ${point(x(t), 11)} -- ${point(x(t), 52)};
  \node[tick,anchor=north] at ${point(x(t), 9.5)} {${t}};`);
  }
  for (const v of yticks) {
    lines.push(tex`  \draw[gridline] ${point(16, y(v))} -- ${point(143, y(v))};
  \node[tick,anchor=east] at ${point(14.5, y(v))} {${v.toFixed(decimals)}};`);
  }
  lines.push(tex`  \draw[black!50,line width=.4pt] (16,52) -- (16,11) -- (143,11);`);
  return { lines, at: (t, v) => point(x(t), y(v)), finish: () => lines.join('\n') + '\n\\end{tikzpicture}}' };
}

function delayChart() {
  const { lines, at, finish } = axes('DelayPlot', 20, 0.93, 1.07,
    [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20], [0.94, 0.96, 0.98, 1, 1.02, 1.04, 1.06], 2,
    'Measurement delay (ms)', tex`Spectral radius \(\rho\)`);
  const coords = radii.slice(0, 21).map((value, t) => at(t, value));
  lines.push(tex`  \draw[black!70,dashed,line width=.55pt] ${at(0, 1)} -- ${at(20, 1)};
  \draw[black!60,line width=.62pt] ${coords.join(' -- ')};`);
  coords.forEach((p, t) => {
    const color = radii[t] < 1 ? 'mfNavy' : 'mfCopper';
    lines.push(tex`  \fill[${color}] ${p} circle[radius=${t === 5 || t === 6 ? 1.05 : 0.72}mm];`);
  });
  lines.push(tex`  \draw[mfNavy,thin] ${coords[5]} -- (54,23) -- (57,23);
  \node[anchor=west,mfNavy] at (58.5,23) {5 ms, \(\rho = ${radii[5].toFixed(4)}\)};
  \draw[mfCopper,thin] ${coords[6]} -- (48,44) -- (45,44);
  \node[anchor=east,mfCopper] at (43.5,44) {6 ms, \(\rho = ${radii[6].toFixed(4)}\)};`);
  return finish();
}

// Drop collinear points only for rendering. Recursively split a segment at
// its largest vertical discrepancy until every original sample lies within
// 0.0015 mm of the interpolated gap (0.031 mm on the printed page).
function simplify(samples) {
  const out = [samples[0]];
  function segment(a, b) {
    let worst = 0.0015, split = null;
    const left = samples[a], right = samples[b];
    for (let j = a + 1; j < b; j++) {
      const t = (samples[j].t - left.t) / (right.t - left.t);
      const error = Math.abs(samples[j].x - (left.x + t * (right.x - left.x)));
      if (error > worst) {
        worst = error;
        split = j;
      }
    }
    if (split === null) out.push(right);
    else {
      segment(a, split);
      segment(split, b);
    }
  }
  segment(0, samples.length - 1);
  return out;
}

function responseChart() {
  const { lines, at, finish } = axes('ResponsePlot', 500, 9.2, 11.2,
    [0, 100, 200, 300, 400, 500], [9.5, 10, 10.5, 11], 1,
    'Time (ms)', tex`Gap \(x\) (mm)`);
  const series = [
    ['plain', 'lqr', 5, 45, 'LQR, 5 ms'],
    ['lagged', 'lqr', 6, 74, 'LQR, 6 ms'],
    ['compensated', 'predict', 6, 103, 'Predictive LQR, 6 ms'],
  ];
  for (const [style, mode, delay, start, label] of series) {
    const { samples, exit } = simulate({ mode, delay, offset: 1, limit: 12, noise: 0 });
    if (exit || samples.some(s => s.x < 9.2 || s.x > 11.2)) throw new Error('Review figure limits');
    lines.push(tex`  \draw[${style}] (${start},45) -- (${start + 7},45);
  \node[anchor=west,font=\footnotesize] at (${start + 8.5},45) {${label}};
  \draw[${style}] plot coordinates {`);
    const coords = simplify(samples).map(s => at(s.t, s.x));
    for (let j = 0; j < coords.length; j += 6) lines.push('    ' + coords.slice(j, j + 6).join(' '));
    lines.push('  };');
  }
  return finish();
}

const output = [
  tex`% Generated with node verification/figures.js. Inputs: design.js and engine.js.
\definecolor{mfNavy}{HTML}{18598C}
\definecolor{mfCopper}{HTML}{AA4220}`,
  delayChart(), responseChart(),
];
fs.writeFileSync(path.join(__dirname, '../paper/curves.tex'), output.join('\n\n') + '\n');
