# Maglev Lab

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/egemenbaha/Robustness-Limits-of-Delay-Compensated-State-Feedback-in-Nonlinear-Magnetic-Levitation/blob/main/colab/01_MaglevLab.ipynb)

**When does a delayed measurement destabilize a levitated sphere?**

Egemen Baha BARUTCU · Engineering Physics and Data Science · December 2026

[Notebook source](01_MaglevLab.ipynb) · [Validation record](validation.json)

## Reference result

With a 1 ms sampling period, the spectral radius of the nominal delayed regulator rises from 0.99447 at 5 ms to 1.01449 at 6 ms. For the predictor at 6 ms, all 2,205 sampled equilibria are locally stable. Only 160 satisfy the 0.05 mm position tolerance.

![Maglev Lab results from an isolated CPU run](reference.png)

## What the checks establish

The sweep covers 57,330 parameter, delay and controller cases. Two nonlinear integrations check the local derivative calculation. A finite grid cannot prove stability for every parameter value. This project reproduces the stability study and excludes the full controller benchmark.

## Run in Colab

Open the notebook and select a standard CPU runtime with High-RAM off. Choose **Runtime → Run all**. The notebook includes its inputs and needs no other project or mounted Drive. Download `MaglevLab-validation.json` from the Files panel to retain a new record before disconnecting. Reading the reference figure and JSON requires no runtime.

## Run locally

From the extracted project directory, create a fresh Python environment. The packages in `requirements.txt` match the tested local CPU environment with Python 3.14.6.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run.py
```

The Python script saves `MaglevLab-figure.png` and `MaglevLab-validation.json` in the working directory. Running it again replaces those two outputs. The reference files remain unchanged.

## Reproducibility

The file `validation.json` contains an isolated local CPU run and this project's section of the earlier combined Colab CPU run. It records versions, measured values and 6 cross-runtime comparisons. Tolerances measure numerical repeatability. They do not measure scientific uncertainty. Execution times include different plotting and import costs.

## Further investigation

Change the coil resistance in a copy and track both equilibrium position and spectral radius. Keep the original run as a reference.
