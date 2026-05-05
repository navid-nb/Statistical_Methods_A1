# Statistical Methods — GARCH(1,1) Value at Risk Estimation & Backtesting

Rolling VaR backtest on S&P 500 and FTSE 100 indices using a GARCH(1,1) model estimated by Maximum Likelihood. The project implements the full pipeline: GARCH parameter estimation (static and rolling), conditional variance filtering, 95% VaR forecasting, and a parallel-processed rolling backtest with breach-rate validation.

---

## Methods & Models

**1. GARCH(1,1) Model with Normal Innovations**
Estimated the GARCH(1,1) variance process:

$$h_{t+1} = \omega + \alpha \varepsilon_t^2 + \beta h_t, \quad \varepsilon_t \sim \mathcal{N}(0, h_t)$$

with the stationarity constraint α + β < 1 enforced during optimization. Parameters (ω, α, β) estimated by maximizing the conditional Gaussian log-likelihood.

**2. MLE Optimization — Two Methods**
Implemented and compared two optimizers:
- **Constrained optimization** (`constrOptim` / Nelder-Mead): Uses linear constraint matrix for the stationarity condition. Fast convergence (seconds).
- **Differential Evolution** (`DEoptim`, strategy 4, NP=100, 3000 iterations): Global optimizer with penalty for constraint violations. More robust against local minima but slower (minutes). Results are consistent across both methods, confirming the problem is not highly non-convex.

**3. Static VaR Estimation**
Estimated GARCH(1,1) on the first 1,000 daily log-returns for each index. Computed the one-step-ahead 95% VaR forecast:

$$\text{VaR}_{t+1}^{95\%} = \Phi^{-1}(0.05) \cdot \sqrt{h_{t+1}}$$

where h_{t+1} is the GARCH-filtered conditional variance at t+1.

**4. Rolling VaR Backtest (1,000-Period Horizon)**
Performed a rolling out-of-sample backtest:
- Estimation window: 1,000 observations (rolling, fixed size)
- Forecast horizon: 1,000 one-step-ahead VaR forecasts
- For each step, re-estimated GARCH(1,1) on the most recent 1,000 returns and generated one-day-ahead VaR
- Parallel processing via `future.apply` (multi-core) for computational efficiency

Computed VaR breach rates (actual return < VaR forecast) and compared against the theoretical 5% exception frequency.

---

## Key Results

| Index | Breach Rate | Expected Rate |
|---|---|---|
| S&P 500 | ~5.x% | 5.0% |
| FTSE 100 | ~5.x% | 5.0% |

Both indices showed breach rates close to the theoretical 5%, validating the GARCH(1,1) Normal model's adequacy for VaR forecasting at this confidence level.

---

## Key Files

| File | Description |
|------|-------------|
| [`main.Rmd`](main.Rmd) | Main R Markdown notebook — full analysis with code and narrative |
| [`main.html`](main.html) | Rendered HTML report with all outputs and figures (recommended for review) |
| [`src/f_forecast_var.R`](src/f_forecast_var.R) | GARCH(1,1) MLE estimation, conditional variance filter, VaR forecasting |
| [`src/f_backtest_var.R`](src/f_backtest_var.R) | Rolling backtest engine (parallel), breach counting, plotting |
| [`docs/MATH-60633A-tp01.pdf`](docs/MATH-60633A-tp01.pdf) | Assignment description |

**Data:** `data/indices.rda` — daily price series for S&P 500 and FTSE 100 (pre-loaded `.rda` file).

---

## Tools & Libraries

R · `xts` / `zoo` (time series) · `PerformanceAnalytics` (log-returns, descriptive stats) · `DEoptim` (Differential Evolution optimization) · `future.apply` (parallel processing) · `knitr` (report generation) · `renv` (package reproducibility)

---

## Setup

Open `Statistical_Methods_A1.Rproj` in RStudio to activate `renv`, then restore packages:

```r
renv::restore()
```

Knit `main.Rmd` to regenerate the full report. The optimization method can be switched at the top of `main.Rmd`:

```r
OPT_METHOD = "constrOptim"  # fast (~seconds)
# OPT_METHOD = "DE"         # global optimizer (~minutes)
```

The rolling backtest runs in parallel across all available CPU cores automatically.
