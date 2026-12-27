# Feedback delay and state prediction in magnetic levitation

[Read the paper](https://egemenbaha.github.io/maglev-lab/paper/MaglevLab.pdf) · [Run the experiment](https://egemenbaha.github.io/maglev-lab/) · [Download all source files](https://github.com/egemenbaha/maglev-lab/archive/refs/heads/main.zip)

This is an educational numerical study in a single-column preprint format. It has no arXiv identifier or claim of peer review.

## Compile

Keep the four TeX files together. [MaglevLab.tex](MaglevLab.tex) contains the text, equations and references. [layout.tex](layout.tex) contains the page layout and apparatus drawing. [curves.tex](curves.tex) and [sensitivity.tex](sensitivity.tex) are generated from the numerical experiment.

From the repository root, use Tectonic.

```sh
tectonic paper/MaglevLab.tex
```

Alternatively, use XeLaTeX from this directory. Run it twice to resolve cross-references.

```sh
xelatex -halt-on-error MaglevLab.tex
xelatex -halt-on-error MaglevLab.tex
```

For Overleaf, upload the four TeX files at the project root and set the compiler to XeLaTeX. No external fonts or bibliography processor are required.

## Reproduce the results

The [repository instructions](../README.md#reproduce-the-study) cover figure generation and solver checks. Regenerate the plots and noise sweep after changing the design or model. The prose, the main results table and the empirical comparison require a separate numerical review after such changes.

| Section | Reproduction files |
| --- | --- |
| 2–4 · Model and controller | [Sampled design](../verification/design.py) and [simulation](../engine.js) |
| 5 · Release | [Numerical checks](../verification/check.py) and [TikZ figures](../verification/figures.js) |
| 6 · Estimation | [Noise trials](../verification/sensitivity.js) and [position-only experiment](../verification/estimated_mpc.md) |
| 7 · Published recordings | [Data provenance and weak-form calculation](../verification/experiment.md) |
