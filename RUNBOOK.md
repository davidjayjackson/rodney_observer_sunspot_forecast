# Runbook: AAVSO Observer Sunspot Forecast (R)

Forecasts monthly sunspot **group counts (G)** for each AAVSO observer with Amazon's
**DeepAR** neural network (GluonTS), run from R via `modeltime.gluonts`.

---

## 1. What is in this repo

| File | Type | Purpose |
|---|---|---|
| `DeepAR.R` | **Main script** (the only one you run) | Loads data, fits DeepAR, makes a 48-month forecast per observer, compares observers statistically, saves plots and the model. |
| `2000_obs.csv` | Input data | AAVSO observer reports, 2000–2022. |
| `app_functions.R` | Helper library | Plotting, periodogram, stationarity/normality tests, window trimming. **Not used by `DeepAR.R`.** |
| `backtest.R` | Helper library | Rolling-origin ARIMA backtest, correlation tests, ACF tests, ARIMA/GARCH/VAR plotting. **Not used by `DeepAR.R`.** |
| `ccm.R` | Helper library | Cross-correlation matrices (R.S. Tsay). **Not used by `DeepAR.R`.** |
| `mq.R` | Helper library | Multivariate Ljung-Box test (Tsay). **Not used by `DeepAR.R`.** |

### Where the Python is

There are **no Python files** in this repo. The Python is hidden behind the R package
`modeltime.gluonts`:

```
DeepAR.R ──► modeltime.gluonts (R) ──► reticulate (R) ──► Python env "r-gluonts"
                                                            ├─ gluonts   (DeepAR model)
                                                            ├─ mxnet / torch (deep-learning backend)
                                                            └─ pandas, numpy
```

`install_gluonts()` builds that Python environment for you once (with Miniconda). That
is what Rodney means by "it uses the OS Python libraries". The environment it builds
pins **old** versions of the Python packages. The upgrade request is about this
environment.

---

## 2. Input data: `2000_obs.csv`

| Column | Meaning |
|---|---|
| `Obs` | Observer code (e.g. `AAP`, `FLET`) |
| `YEAR`, `MONTH` | Observation month (month is 1–12, not zero-padded) |
| `G` | Sunspot **group** count ← **this is what gets modeled** |
| `S` | Individual spot count |
| `Wolf` | Wolf number = 10·G + S |

Profile (checked 2026-12-08): 8,712 rows, 68 observers, 2000–2022, no missing `G`, no
duplicate observer-month rows.

**Filter:** `DeepAR.R` keeps only observers with **at least 200 monthly reports**. Right now
that is **12 observers**: ARAG, BARH, BROB, BXZ, CHAG, CKB, DUBF, FLET, HKY, KNJS, RJV, SIMC.

To refresh the data, replace the CSV with a file that has the same columns and header.

---

## 3. One-time setup

### 3.1 R packages

R 4.6.2 is installed at `C:\Program Files\R\R-4.6.2`. Install what is missing:

```r
install.packages(c("remotes", "reticulate", "tidymodels", "tidyverse", "timetk",
                   "modeltime", "npmv"))
remotes::install_github("business-science/modeltime.gluonts")

# Only needed if you use the helper libraries:
install.packages(c("fBasics", "fUnitRoots", "TSA", "forecast",
                   "depmixS4", "quantmod", "timeDate", "ggplot2"))
```

Status on this machine (2026-12-08):

| Already installed | Missing |
|---|---|
| tidymodels 1.5.0, tidyverse 2.0.0, timetk 2.9.1, npmv 2.5.0, forecast 9.0.2, quantmod 0.4.29, timeDate | **modeltime.gluonts, modeltime, reticulate, remotes**, fBasics, fUnitRoots, TSA, depmixS4 |

### 3.2 Python environment (GluonTS)

Run this once in R, then **restart R**:

```r
library(modeltime.gluonts)
install_gluonts(fresh_install = TRUE, include_pytorch = TRUE)
# Session > Restart R in RStudio
```

This installs Miniconda (if it isn't already there) and creates a conda env named
`r-gluonts`. The system Python (3.13 on this machine) is **not** used. The env pins old
versions of Python, MXNet and GluonTS, and MXNet does not support current Python
versions or Apple Silicon Macs. This is the part that needs upgrading for current
Windows/macOS. See section 7.

Check that it works:

```r
library(modeltime.gluonts)
reticulate::py_config()            # should point at the r-gluonts env
reticulate::py_module_available("gluonts")   # TRUE
```

### 3.3 Output folder

The script writes plots to `../Plots/10_module/`, which is **outside the repo**. Create it
or `png()` will fail:

```r
dir.create("../Plots/10_module", recursive = TRUE, showWarnings = FALSE)
```

(Or change both `png()` paths in `DeepAR.R` to a folder inside the project.)

---

## 4. Running it

1. Open `rodney_observer_sunspot_forecast.Rproj` in RStudio. This makes the working
   directory the repo root, which the relative paths need.
2. Open `DeepAR.R` and run it top to bottom (Ctrl+Shift+Enter), or from a shell:
   ```
   "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" DeepAR.R
   ```
3. Expect it to take a few minutes. Training is 5 epochs on CPU.

### What each step does

| Lines | Step | Notes |
|---|---|---|
| 16–33 | Load libraries | Python is bound when `modeltime.gluonts` loads. |
| 39–43 | Read CSV, build `date` | Each month becomes the 15th of that month. |
| 46–60 | Reshape and filter | Columns become `id`/`date`/`value` (= G). Keeps observers with >199 rows. |
| 64–71 | Plot history | Faceted time series, one panel per observer (on screen). |
| 75–81 | Forecast frame | `HORIZON <- 48` months of future dates per observer. |
| 87–95 | **Fit DeepAR** | `freq="M"`, `prediction_length=48`, `lookback_length=96`, `epochs=5`. One global model across all observers. |
| 100–106 | Forecast | Point forecast plus confidence intervals, kept with the actuals. |
| 111–122 | Save forecast plot | `../Plots/10_module/DeepARforecasts.png` |
| 127–137 | Compare observers | Histogram of predictions, then `npmv::nonpartest` (nonparametric multivariate test, 1,000 permutations). Tests whether forecasts differ by observer. |
| 139–161 | Boxplot and CI table | `../Plots/10_module/DeepARnp.png`. Table `A` has each observer's upper CI, median and lower CI. |
| 165–169 | Save and reload model | Writes the folder `deepar_model/` in the repo root. |

### Outputs

| Output | Where |
|---|---|
| Forecast plot | `../Plots/10_module/DeepARforecasts.png` |
| Observer boxplot | `../Plots/10_module/DeepARnp.png` |
| Saved model | `./deepar_model/` (consider adding to `.gitignore`) |
| Console | `nonpartest` results; table `A` (uci/med/lci per observer) |

### Parameters you can change

| Variable | Line | Default | Effect |
|---|---|---|---|
| `HORIZON` | 75 | 48 | Forecast months. The comment says "13 for 1 quarter", but a quarter is **3** months. |
| `>199` threshold | 54 | 200 reports | Minimum history an observer needs to be included. |
| `epochs` | 92 | 5 | More epochs train longer and may fit better. |
| `lookback_length` | 91 | 2 × HORIZON | Context window the network sees. |
| `ylim=c(-1,8)` | 140 | fixed | Boxplot axis. The text labels are placed at y = 7.55–7.95, so change both together. |

DeepAR is stochastic, so the numbers change slightly from run to run. For repeatable
results, set seeds before fitting: `set.seed()` in R and the Python/MXNet seed via
`reticulate`.

---

## 5. Using the helper libraries

They are function collections. Load them with `source()`:

```r
source("app_functions.R")   # installs depmixS4/quantmod automatically if missing
source("backtest.R")
source("ccm.R"); source("mq.R")
```

Main functions:

- **Stationarity and diagnostics:** `tests(x)` returns a table of the mean, constant-mean,
  constant-variance, skewness, kurtosis, Ljung-Box and ADF tests. `findPeriod(x, d)` finds the
  dominant cycle (it should come out near 11 years, i.e. ~132 months, for sunspots).
  Also `acfIndividual()`.
- **ARIMA backtest:** `m <- arima(...); b <- backtest(m, rt, orig, h)` prints and returns the
  RMSE and MAE by horizon.
- **Multivariate:** `ccm(x, lags)` for cross-correlation matrices, `mq(x, lag)` for the
  multivariate Ljung-Box test.

**Watch out:**

- `app_functions.R` and `backtest.R` both define `plot_decomp`, `plot_forecast`,
  `skewnessTest`, `kurtosisTest`, `meanTest` and `varianceTest`, **with different
  signatures**. Whichever file you source last wins.
- `plot_backtest()` uses an undefined variable `m2` (it should be `m`), so it fails unless
  `m2` exists globally.
- `forecast_var()` reads global `phi` and `ph0`, which must be defined first.
- `ccm()` pauses with `readline()` after 9 plots, so it is interactive only.
- `plot_raw()`, `plot_fit()` and the first `plot_forecast()` rely on functions that are not in
  the repo (`xticks`, `date_ticks`; `Rprogs.R` is commented out).

---

## 6. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `there is no package called 'modeltime.gluonts'` | Install from GitHub (section 3.1). |
| `ModuleNotFoundError: gluonts` / Python not found | Run `install_gluonts()`, **restart R**, check `reticulate::py_config()`. |
| reticulate binds to the system Python 3.13 | Before loading the library, run `Sys.setenv(GLUONTS_PYTHON = "<path to r-gluonts python.exe>")`, or `reticulate::use_condaenv("r-gluonts", required = TRUE)`. |
| conda/pip fails to resolve old mxnet | The pinned stack is too old for current OS/Python. See section 7. |
| `png(...)`: unable to start device / cannot open file | `../Plots/10_module/` doesn't exist (section 3.3). |
| `nonpartest` very slow | Lower `permreps` (e.g. 200) while testing. |
| ggplot warnings about `..density..` / `size` | Deprecations in newer ggplot2 (they only affect the helper libraries). Harmless. |
| Forecasts look flat or noisy | `epochs = 5` is very low. Try 20–50. |

---

## 7. Upgrade notes (the open request from Rodney)

`modeltime.gluonts` is no longer actively maintained, and its default env relies on
MXNet, which upstream has retired. Options, from least to most work:

1. **Keep `modeltime.gluonts`, use the PyTorch engine.** Build a modern conda env
   (Python 3.10–3.11, `gluonts[torch]`, `torch`, `pandas`). Point reticulate at it, and
   switch the engine to `set_engine("torch")` if your package version supports it. You may
   still hit API breaks between the old R bindings and newer GluonTS.
2. **Call GluonTS directly from Python.** Write a small `deepar.py` (GluonTS + PyTorch,
   `DeepAREstimator`) that reads the CSV and writes the forecasts to CSV. Keep R for the
   plots and the `npmv` analysis. This is the most portable across Windows and macOS
   (Apple Silicon included).
3. **Stay all-R.** Swap DeepAR for a supported model in `modeltime` (e.g. `prophet`,
   `arima_reg`, `nnetar_reg`), or use the `torch` R package. No Python needed.

Whichever option you choose, test the results the same way: compare the per-observer
median/CI table `A` and the `nonpartest` p-values against a run on the current setup.

---

## 8. Quick checklist

- [ ] R packages installed (section 3.1)
- [ ] `install_gluonts()` run once, R restarted, `py_module_available("gluonts")` is TRUE
- [ ] `../Plots/10_module/` exists
- [ ] Opened via `.Rproj` (working directory = repo root)
- [ ] Ran `DeepAR.R` and found 2 PNGs, the `deepar_model/` folder and table `A` in the console
