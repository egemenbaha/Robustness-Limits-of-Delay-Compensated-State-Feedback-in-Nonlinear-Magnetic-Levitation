# Robustness Limits of Delay-Compensated State Feedback in Nonlinear Magnetic Levitation

[Read the paper](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/paper/MaglevLab.pdf?v=3) · [Run the experiment](https://egemenbaha.github.io/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/) · [Download all source files](https://github.com/egemenbaha/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/archive/refs/heads/main.zip)

This is an educational numerical study in a single-column preprint format. It has no arXiv identifier or claim of peer review.

## Compile

Keep all seven TeX files together. [MaglevLab.tex](MaglevLab.tex) contains the text, equations and references. [layout.tex](layout.tex) contains the page layout and apparatus drawing. [curves.tex](curves.tex) and [sensitivity.tex](sensitivity.tex) come from the nominal experiment. [robustness.tex](robustness.tex) contains Sections 7–12. [stability.tex](stability.tex) and [outcomes.tex](outcomes.tex) contain the generated maps, plots and result tables.

From the repository root, use Tectonic.

```sh
tectonic paper/MaglevLab.tex
```

Alternatively, use XeLaTeX from this directory. Run it twice to resolve cross-references.

```sh
xelatex -halt-on-error MaglevLab.tex
xelatex -halt-on-error MaglevLab.tex
```

For Overleaf, upload all seven TeX files at the project root and set the compiler to XeLaTeX. No external fonts or bibliography processor are required.

## Reproduce the results

The [repository instructions](../README.md#reproduce-the-study) cover figure generation and solver checks. Regenerate the plots and noise sweep after changing the design or model. The prose, the main results table and the empirical comparison require a separate numerical review after such changes.

| Section | Reproduction files |
| --- | --- |
| 2–4 · Model and controller | [Sampled design](../verification/design.py) and [simulation](../engine.js) |
| 5 · Release | [Numerical checks](../verification/check.py) and [TikZ figures](../verification/figures.js) |
| 6 · Estimation | [Noise trials](../verification/sensitivity.js) and [position-only experiment](../verification/estimated_mpc.md) |
| 7–8 · Equilibria and stability | [Grid and independent checks](../verification/stability.md) |
| 9–12 · Monte Carlo study | [Protocol](../verification/robustness.md) and [numerical results](../verification/summary.json) |
| 13 · Cross-checks | [Independent solver](../verification/crosscheck.py) |
| Appendix A · Published recordings | [Data provenance and weak-form calculation](../verification/experiment.md) |
