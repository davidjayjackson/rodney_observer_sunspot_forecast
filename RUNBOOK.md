# Runbook: AAVSO Observer Sunspot Forecast (R)

Forecasts monthly sunspot **group counts (G)** for each AAVSO observer with a
neural-network autoregression (**NNETAR**). It uses R packages only, with no Python.

The script is `NNETAR.R`. It replaced the original `DeepAR.R`, which needed an old Python
environment (see [section 8](#8-history-the-original-deeparr)).

A Python version of the same analysis is in the Jupyter notebook `nnetar_forecast.ipynb`.
See [section 11](#11-python-version-nnetar_forecastipynb).

---

## 1. Quick start

1. Install the R packages (section 2), once.
2. Open `rodney_observer_sunspot_forecast.Rproj` in RStudio. This makes the working
   directory the repo root, which the relative paths need.
3. Run `NNETAR.R` top to bottom (Ctrl+Shift+Enter), or from a shell:
   ```
   "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" NNETAR.R
   ```
4. It takes about 1 minute. Results go to `Plots/`, `models/` and the console (section 6).

---

## 2. R packages to install

R 4.6.2 (`C:\Program Files\R\R-4.6.2`). "Installed" shows the versions on this machine as
of 2026-12-08. The packages these depend on (e.g. `forecast`, `ggplot2`, `parsnip`)
install automatically.

**Required for `NNETAR.R`:**

| Package | Used for | Installed |
|---|---|---|
| `tidymodels` | Model workflows and recipes (`workflow`, `recipe`) | 1.5.0 |
| `tidyverse` | Data handling (`dplyr`), plotting (`ggplot2`) | 2.0.0 |
| `timetk` | Time-series tools: filling gaps (`pad_by_time`), interpolation (`ts_impute_vec`), plots | 2.9.1 |
| `modeltime` | NNETAR model (`nnetar_reg`), per-observer fitting, forecasts | 1.3.5 |
| `npmv` | Nonparametric multivariate test comparing observers (`nonpartest`) | 2.5.0 |

```r
install.packages(c("tidymodels", "tidyverse", "timetk", "modeltime", "npmv"))
```

**Only for the helper libraries (`app_functions.R`, `backtest.R`):**

| Package | Used for | Installed |
|---|---|---|
| `fBasics` | `basicStats()` summary statistics | 4052.98 |
| `fUnitRoots` | `adfTest()` unit-root test | 4052.82 |
| `TSA` | `periodogram()` | 1.3.1 |
| `forecast` | `msts()`, ARIMA tools | 9.0.2 |
| `timeDate` | `skewness()`, `kurtosis()` | 4052.112 |
| `ggplot2` | Histograms (included in `tidyverse`) | — |
| `depmixS4` | Loaded (and auto-installed) by `app_functions.R`, but no function in the repo uses it | 1.5.4 |
| `quantmod` | Loaded (and auto-installed) by `app_functions.R`, but no function in the repo uses it | 0.4.29 |

```r
install.packages(c("fBasics", "fUnitRoots", "TSA", "forecast", "timeDate",
                   "ggplot2", "depmixS4", "quantmod"))
```

`ccm.R` and `mq.R` use base R only.

**Check that everything is installed:**

```r
pkgs <- c("tidymodels", "tidyverse", "timetk", "modeltime", "npmv")
pkgs[!pkgs %in% rownames(installed.packages())]   # character(0) = all present
```

---

## 3. What is in this repo

| File / folder | Type | Purpose |
|---|---|---|
| `NNETAR.R` | **Main script** | Loads data, fits NNETAR per observer, makes a 48-month forecast, compares observers statistically, saves plots and models. |
| `2000_obs.csv` | Input data | AAVSO observer reports, 2000–2022. |
| `app_functions.R` | Helper library | Plotting, periodogram, stationarity/normality tests, window trimming. Not used by `NNETAR.R`. |
| `backtest.R` | Helper library | Rolling-origin ARIMA backtest, correlation tests, ACF tests, ARIMA/GARCH/VAR plotting. Not used by `NNETAR.R`. |
| `ccm.R` | Helper library | Cross-correlation matrices (R.S. Tsay). Not used by `NNETAR.R`. |
| `mq.R` | Helper library | Multivariate Ljung-Box test (Tsay). Not used by `NNETAR.R`. |
| `Plots/` | Output | Forecast and boxplot PNGs (tracked in git). |
| `models/` | Output | Saved fitted models (git-ignored; created by the script). |

---

## 4. Input data: `2000_obs.csv`

| Column | Meaning |
|---|---|
| `Obs` | Observer code (e.g. `AAP`, `FLET`) |
| `YEAR`, `MONTH` | Observation month (month is 1–12, not zero-padded) |
| `G` | Sunspot **group** count ← **this is what gets modeled** |
| `S` | Individual spot count |
| `Wolf` | Wolf number = 10·G + S |

Profile (checked 2026-12-08): 8,712 rows, 68 observers, 2000–2022, no missing `G`, no
duplicate observer-month rows.

**Filter:** observers need at least `MIN_REPORTS` (200) monthly reports. Right now that is
**12 observers**: ARAG, BARH, BROB, BXZ, CHAG, CKB, DUBF, FLET, HKY, KNJS, RJV, SIMC.

**Gaps:** most of these observers are missing 30–59 months, mostly around 2006–2009.
CHAG has no gaps, and FLET and SIMC have only a few. NNETAR needs a regular monthly
series, so the script fills each gap by linear interpolation. It prints how many months
it filled for each observer.

To refresh the data, replace the CSV with a file that has the same columns and header.

---

## 5. What `NNETAR.R` does, step by step

| Lines | Step | Notes |
|---|---|---|
| 22–26 | Load libraries | |
| 28–34 | Settings | Sets the seed and the `HORIZON`, `MIN_REPORTS` and `TEST_MONTHS` constants; creates `Plots/` and `models/`. |
| 39–47 | Read CSV, build `date` | Each month becomes the 15th of that month. Counts reports per observer. |
| 50–61 | Filter and fill gaps | Keeps qualifying observers, pads missing months, interpolates (`imputed` flags filled rows). |
| 66–74 | Plot history | Faceted time series, one panel per observer (on screen, or `Rplots.pdf` under Rscript). |
| 80–84 | Nested setup | One series per observer, with 48 future months appended and the last 24 months held out. |
| 91–104 | Define model | `nnetar_reg`: lag order chosen per observer, 10 hidden units, 20 networks averaged, weight decay 0.1. |
| 106–117 | **Fit and test** | Fits on the training months and prints hold-out MAE, RMSE, MASE and R² per observer. |
| 122–128 | Refit and forecast | Refits on the full history and forecasts 48 months. Confidence intervals come from the hold-out residuals. |
| 133–143 | Save forecast plot | `Plots/NNETARforecasts.png` |
| 148–159 | Compare observers | Histogram of predictions, then `npmv::nonpartest` (1,000 permutations). Tests whether forecasts differ by observer. |
| 161–181 | Boxplot and CI table | `Plots/NNETARnp.png`. Table `A` has each observer's upper CI, median and lower CI. |
| 186–187 | Save and reload models | `models/nnetar_nested.rds` |

---

## 6. Outputs and settings

### Outputs

| Output | Where |
|---|---|
| Forecast plot | `Plots/NNETARforecasts.png` |
| Observer boxplot | `Plots/NNETARnp.png` |
| Fitted models | `models/nnetar_nested.rds` (git-ignored). Reload with `readRDS()`. |
| Console | Months filled per observer, hold-out accuracy table, `nonpartest` results, table `A` |

### Settings you can change

| Setting | Line | Default | Effect |
|---|---|---|---|
| `set.seed()` | 28 | 2022 | NNETAR starts from random weights. Keep the seed fixed for repeatable results. |
| `HORIZON` | 30 | 48 | Forecast months (3 = one quarter). |
| `MIN_REPORTS` | 31 | 200 | Minimum history an observer needs to be included. |
| `TEST_MONTHS` | 32 | 24 | Hold-out length for accuracy and confidence intervals. |
| `hidden_units` | 97 | 10 | Network size. |
| `num_networks` | 98 | 20 | Networks averaged per observer. More is smoother but slower. |
| `penalty` | 99 | 0.1 | Weight decay (regularization). |
| `epochs` | 100 | 100 | Maximum training iterations per network. |

### How to read the results

- In the 2026-12-08 run, hold-out MASE was above 1 for every observer. That means the
  forecasts were less accurate than simply repeating the last value (a naive forecast).
- The ~11-year solar cycle is too long to model as a season with only about 22 years
  of data. Forecasts therefore level off over 48 months, and they won't anticipate a
  cycle peak or decline.
- Treat the forecasts as smoothed trend estimates, not cycle predictions. The observer
  comparison (`nonpartest`, table `A`) is the main result.

---

## 7. Using the helper libraries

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

## 8. History: the original `DeepAR.R`

The project started with `DeepAR.R` (Jamie D. Riggs, Ph.D., August 2022). It used
Amazon's DeepAR network from the Python library GluonTS, called from R via
`modeltime.gluonts` and `reticulate`. It needed a conda environment that
`install_gluonts()` built with old, pinned Python packages (including MXNet, which is no
longer maintained). That environment doesn't install cleanly on current Windows/macOS,
so `NNETAR.R` replaced it and `DeepAR.R` was deleted. `DeepAR.R` never ran successfully
on this machine.

Main differences:

- DeepAR trained one global model across all observers. NNETAR fits one small network
  per observer.
- DeepAR handled missing months internally. NNETAR uses interpolated months.
- DeepAR wrote `Plots/DeepAR*.png` and saved its model to `deepar_model/`. That folder
  is still listed in `.gitignore`.

To get it back from git history:

```
git checkout ef42352 -- DeepAR.R
```

---

## 9. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `there is no package called ...` | Install the packages in section 2. |
| `cannot open file '2000_obs.csv'` | The working directory isn't the repo root. Open via the `.Rproj`, or `setwd()` to the repo. |
| Accuracy table shows `mape = Inf` | Some observers have months with G = 0, so percentage error is undefined. Use MAE, RMSE or MASE instead. (The script prints only those.) |
| Warning: "some notches went outside hinges" | Some observers' forecasts are nearly flat, so their boxes are very narrow. Harmless. |
| `nonpartest` very slow | Lower `permreps` (e.g. 200) while testing. |
| Results differ slightly between runs | The seed was changed or removed. Keep `set.seed()` at the top. |
| `Rplots.pdf` appears in the repo root | Rscript writes on-screen plots there. Harmless, and git-ignored. |
| ggplot warnings about `..density..` / `size` | Deprecations in newer ggplot2 (they only affect the helper libraries). Harmless. |

---

## 10. Quick checklist

- [ ] R packages installed (section 2)
- [ ] Opened via `.Rproj` (working directory = repo root)
- [ ] Ran `NNETAR.R` and found 2 PNGs in `Plots/`, `models/nnetar_nested.rds`, and the
      accuracy table and table `A` in the console

---

## 11. Python version: `nnetar_forecast.ipynb`

A Jupyter notebook that does the same analysis as `NNETAR.R` in Python 3 (tested with
Python 3.13 on Windows 11). It doesn't need R, GluonTS or MXNet.

### Setup (once)

From the repo root, create a virtual environment and install `requirements.txt`:

```
python -m venv .venv
.venv\Scripts\activate          # Windows
source .venv/bin/activate       # macOS / Linux
pip install -r requirements.txt
```

| Package | Used for | Tested version |
|---|---|---|
| `numpy`, `pandas` | Data handling, gap filling | 2.5.5, 3.1.2 |
| `scikit-learn` | The networks (`MLPRegressor`) | 1.10.0 |
| `scipy` | Kruskal–Wallis and permutation test | 1.18.1 |
| `matplotlib` | Plots | 3.11.2 |
| `jupyterlab`, `ipykernel`, `nbconvert` | Running the notebook | 4.6.7, 7.4.0, 7.17.2 |

### Running it

- Interactively: `jupyter lab nnetar_forecast.ipynb`, then **Run > Run All Cells**.
- From a shell, saving the results into the notebook:
  ```
  jupyter nbconvert --to notebook --execute --inplace nnetar_forecast.ipynb
  ```

Start Jupyter from the repo root. It takes about 1 minute.

### Outputs

| Output | Where |
|---|---|
| Forecast plot | `Plots/NNETARforecasts_python.png` |
| Observer boxplot | `Plots/NNETARnp_python.png` |
| Fitted models | `models/nnetar_python.pkl` (git-ignored). Reload with `pickle.load()`. |
| Tables | In the notebook: months filled, hold-out accuracy, Kruskal–Wallis test, CI table |

The plot file names end in `_python` so they don't overwrite the R plots. Settings
(`HORIZON`, `MIN_REPORTS`, `TEST_MONTHS`, `HIDDEN`, `NETWORKS`, `DECAY`, `EPOCHS`, `SEED`)
are in the first code cell.

### How it compares with `NNETAR.R`

- **Same:** data, filter (the same 12 observers), linear gap filling, 24-month hold-out,
  48-month horizon, network settings, 20-network average, conformal 95% intervals,
  accuracy formulas, and notched-boxplot statistics.
- **Lag order:** the notebook includes its own version of R's `ar()` AIC selection. On
  2026-12-09 it chose the same lag order as R for all 12 observers.
- **Networks:** scikit-learn's L-BFGS instead of `nnet`'s BFGS, and the biases are not
  penalized. The networks also start from different random weights. So forecasts are
  close to R's in some panels and differ in others, which shows how much these 4-year
  forecasts depend on the random start.
- **Observer comparison:** `npmv::nonpartest` has no Python version. The notebook uses the
  Kruskal–Wallis rank test with a 1,000-permutation p-value. Both tests ask whether the
  observers' forecasts come from the same distribution.
- In the 2026-12-09 run, hold-out MASE was above 1 for 11 of 12 observers (CKB: 0.81).
  The cautions in section 6 apply here too.
