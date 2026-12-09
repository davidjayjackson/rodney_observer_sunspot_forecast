# rodney_observer_sunspot_forecast
```
David,
It uses the ‘older’ R libraries to work out the neural network for the Amazon deep state.
So Amazon can predict and forecast various market strategies.  For the AAVSO it predicts the sunspot numbers by observers.
The problem now is it uses the old python 2.7 rather than the 3.8 environment for the deepar_function.
So we need Claude to update all the python for recent OS (Mac and Windows).
Ask Claude to upgrade all R and Python libraries for the Amazon deep state networks.  

Follow up emails with Rodney.

My Email:
Rodney,
You only sent me the R code, not any Python?
David

Rodney's reply:
David,

It uses the OS python libraries on your OS.  Ask Claude how it works. 

Rodney
```

## Old code vs. new R-only code

The project originally forecast with `DeepAR.R` (Jamie D. Riggs, Ph.D., 2022). That
script used Amazon's DeepAR network from the Python library GluonTS, which R reached
through the `modeltime.gluonts` and `reticulate` packages. There were no Python files
in the repo: `install_gluonts()` built a hidden conda environment with old, pinned
Python packages (including MXNet, which is no longer maintained). That is the "OS python
libraries" in the emails above. The environment no longer installs cleanly on current
Windows/macOS.

It has been replaced by **`NNETAR.R`**, which uses **R packages only** (no Python). It
uses a neural-network autoregression (`forecast::nnetar`, run through `modeltime`) and
keeps the same data, filter, 48-month horizon and observer comparison. See
[RUNBOOK.md](RUNBOOK.md) for setup and how to run it. `DeepAR.R` was deleted but can be
restored with `git checkout ef42352 -- DeepAR.R`.

### How the two work

| | Old: `DeepAR.R` (Python) | New: `NNETAR.R` (R only) |
|---|---|---|
| Model | One global network trained on all 12 observers together | A separate small network for each observer (20 averaged) |
| History used | Looks back 96 months | A few recent months (chosen automatically) |
| Missing months | Handled inside the model | Filled by straight-line interpolation first |
| Uncertainty bands | Requested, but none appeared in the plot | From each observer's errors on the last 24 months |
| Accuracy check | None | Hold-out test on the last 24 months |
| Repeatable | No seed set, so each run differs | Seeded, so each run gives the same results |
| Setup | R packages, plus a conda Python environment | R packages only; runs in about 1 minute |

### How the results differ

| Old: DeepAR | New: NNETAR |
|---|---|
| ![DeepAR forecasts](Plots/DeepARforecasts.png) | ![NNETAR forecasts](Plots/NNETARforecasts.png) |

The approximate values below are read by eye from the two plots.

- **Forecast shape.** DeepAR's forecasts rise for a year or two and then decline toward
  about 3 groups by 2026. That matches a solar-cycle peak and decline, broadly what Solar
  Cycle 25 did after peaking around late 2024. NNETAR's forecasts mostly level off,
  because it only looks a few months back and can't carry the cycle's momentum forward.
- **Differences between observers.** DeepAR pools all observers, so its forecasts converge
  to similar values. NNETAR keeps each observer's own level, from about 1.2 groups (CHAG)
  to about 7.4 (ARAG). As a result, NNETAR's observer comparison (`npmv::nonpartest`)
  finds very strong differences between observers (p ≈ 0).
- **Individual observers can go opposite ways.** For example, DUBF declines under
  DeepAR but rises under NNETAR, and BARH does the reverse.
- **DeepAR problems:** SIMC's forecast goes **below zero**, which is impossible for a
  count. The plot shows no uncertainty bands. The DeepAR plot is one unseeded run, so
  rerunning it would give somewhat different lines.
- **NNETAR problems:** on the 24-month hold-out it was less accurate than simply
  repeating the last value (MASE > 1 for every observer), and its uncertainty bands are
  probably too narrow.

**Bottom line:** DeepAR's forecast shape is more realistic. NNETAR runs anywhere with no
Python, is repeatable, and separates observers more clearly. For predicting future
sunspot counts, NNETAR is currently weaker. For comparing observers, which is what
table `A` and `nonpartest` are for, it works well.

A possible improvement is to give NNETAR a much longer look-back (24–96 months) so it
can follow the cycle the way DeepAR does. Both versions could then be checked against
AAVSO data from 2022 onward.

## Python version

`nnetar_forecast.ipynb` is a Jupyter notebook that does the same NNETAR analysis in
Python 3, using scikit-learn and no R. Install the packages with
`pip install -r requirements.txt`. See [RUNBOOK.md, section 11](RUNBOOK.md#11-python-version-nnetar_forecastipynb).
