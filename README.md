# Conformal Budget Risk Corridors

A strictly frequentist, distribution-free R and Quarto portfolio project demonstrating **Adaptive Conformal Inference (ACI)** for FP&A cash buffer and contingency corridor sizing. Built downstream of a 106-month U.S. Census EITS backtest (`2018-01` to `2026-10`) using public FRED data with zero employer IP overlap and zero look-ahead bias.

## Key Results

- **Backtest Scope:** Strictly causal expanding-window evaluation across 3 Census EITS series (`Retail_SA`, `Wholesale_SA`, `Retail_NSA`), 4 horizons (`h = 1, 3, 6, 12`), and 2 nominal targets (`80%`, `90%`) — 12,720 scored prediction intervals across 5 methods (`2015-01`–`2017-12` used solely as causal burn-in).
- **Parametric Failure in Shocks:** 90% Gaussian `Parametric ETS` holds **91.8%** coverage during Calm periods but collapses to **69.1%** during the Acute Shock (`2020-04` to `2022-03`)—and falls to **54.2%** at `h = 12` (**34.7%** at the 80% target).
- **Operational Calm Efficiency (`h = 1`, 90% Target):** `ACI (g = 0.05)` holds **90.7%** empirical coverage while reducing idle monthly cash reserves by **23%** (**$2.98M** vs. **$3.89M** per $100M monthly revenue) and outperforming Parametric ETS on proper Winkler score (**9.1** vs. **10.3**).
- **Operational Shock Defense (`h = 1`, 90% Target):** `ACI (g = 0.05)` lifts Acute Shock coverage from **80.6%** (ETS) to **90.3%**; `Rolling Conformal` and `ACI (g = 0.01 / 0.10)` reach **91.7%**.
- **Executive Deliverable:** Compiled 7-slide 16:9 Beamer briefing at [`report/executive_briefing.pdf`](report/executive_briefing.pdf).

## Operational Cash Corridor Sizing (`h = 1` & `h = 3`, 90% Nominal Target)

Monthly contingency reserve translated into `±$M` per `$100M` monthly revenue run-rate (pooled across all 3 EITS series):

| Horizon | Method | Calm Cov | Calm Buffer | Calm Winkler | Shock Cov | Shock Buffer | Shock Winkler |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `1m` | Parametric ETS | 94.7% | $3.89M | 10.3 | 80.6% | $5.39M | 48.4 |
| `1m` | Rolling Conformal | 94.3% | $3.72M | 9.8 | 91.7% | $15.54M | 55.4 |
| `1m` | ACI (`g = 0.01`) | 92.3% | $3.41M | 9.4 | 91.7% | $15.35M | 55.0 |
| `1m` | ACI (`g = 0.05`) | 90.7% | $2.98M | 9.1 | 90.3% | $21.72M | 66.6 |
| `1m` | ACI (`g = 0.10`) | 89.0% | $2.56M | 8.5 | 91.7% | $17.48M | 53.5 |
| `3m` | Parametric ETS | 92.3% | $6.14M | 14.7 | 72.2% | $8.19M | 88.3 |
| `3m` | Rolling Conformal | 92.3% | $6.06M | 15.4 | 80.6% | $18.37M | 97.2 |
| `3m` | ACI (`g = 0.01`) | 92.3% | $9.71M | 22.7 | 83.3% | $55.99M | 162.0 |
| `3m` | ACI (`g = 0.05`) | 89.8% | $5.21M | 14.6 | 84.7% | $58.45M | 169.5 |
| `3m` | ACI (`g = 0.10`) | 87.4% | $4.08M | 12.2 | 84.7% | $37.95M | 132.6 |

## Methodology & Risk Governance

Standard `ETS` intervals rely on Gaussian, constant-variance innovation assumptions that break down immediately during regime shifts. This pipeline decouples point forecasting (positive-domain log-damped `ETS`) from uncertainty calibration using distribution-free conformal quantiles:

1. **Scale-Free Nonconformity Score:** $s_i = |y_i - \hat{y}_i| / \hat{y}_i$, preventing double-counting of baseline ETS variance inflation during shocks.
2. **Strict Causal Multi-Horizon Lag:** At forecast origin $t$, only matured past forecasts satisfying $s + h \le t$ enter the $W = 24$ trailing calibration window and online feedback loop.
3. **Online ACI Update (Gibbs & Candès):**
   $$\alpha_{t+1} = \mathrm{clip}\!\big(\alpha_t + \gamma(\alpha - \mathrm{err}_t),\; 0,\; 0.99\big)$$
   where $\mathrm{err}_t = \mathbf{1}\{y_t \notin [L_t, U_t]\}$ is evaluated strictly on matured outcomes. An anti-windup floor ($\alpha_{\min} = 0$) prevents prolonged shock streaks from driving $\alpha_t$ deeply negative, and a bounded linear tail cap ($1.25 \times \max s_i$) keeps contingency corridors finite when $\alpha_t < \frac{1}{W+1}$.

### Practical FP&A Governance Rules & Caveats

- **Next-Month Treasury (`h = 1`):** Deploy `ACI (g = 0.05)` directly—preserves ~90% coverage across both regimes while freeing 23% of idle Calm cash reserves.
- **Quarterly Liquidity (`h = 3`):** Pair `ACI (g = 0.05)` in Calm ($5.21M buffer) with a winsorized outlier cap or `Rolling Conformal` ($18.37M shock buffer). Because $\alpha_t < \frac{1}{W+1}$ snaps to the single largest trailing error (`2020 Apr`) until it exits the 24-month window, uncapped ACI can over-reserve cash following one-off pandemic cliffs.
- **Annual Budgeting (`h = 12`):** Any strictly causal online rule faces a hard 12-month observation lag before learning an annual forecast missed; combine conformal corridors with executive scenario stress-testing rather than trailing quantiles alone.

## Repository Structure

```text
conformal-budget-risk/
├── R/
│   ├── 01_load_forecasts.R         # FRED EITS pull + causal log-damped ETS walk-forward
│   ├── 02_conformal_intervals.R    # Parametric, Rolling Conformal, and ACI (gamma grid)
│   └── 03_metrics_and_plots.R      # Coverage, Winkler score, cash buffers, & ggplot2 figures
├── data/
│   └── eits_panel.csv              # Cached U.S. Census EITS panel (2015-01 to 2026-10)
├── artifacts/
│   ├── coverage_width_summary.csv
│   ├── shock_vs_calm_summary.csv
│   ├── gamma_sensitivity.csv
│   ├── cash_corridor_sizing.csv
│   ├── fig1_shock_fan_chart.png
│   ├── fig2_rolling_coverage.png
│   ├── fig3_coverage_vs_width.png
│   └── fig4_gamma_sensitivity.png
├── report/
│   ├── executive_briefing.qmd      # 7-slide 16:9 Quarto Beamer source
│   └── executive_briefing.pdf      # Compiled executive deck
├── .gitignore
└── README.md
```

## Reproduction

```r
source("R/01_load_forecasts.R")
source("R/02_conformal_intervals.R")
source("R/03_metrics_and_plots.R")
```

Compile the Beamer executive briefing from the terminal (or click **Render** in RStudio):

```bash
quarto render report/executive_briefing.qmd
```

## Governance & Scope

- **Public Data Only:** Uses public U.S. Census EITS series (`RSAFS`, `WHLSLRSMSA`, `RSAFSNA`) via FRED; zero employer IP.
- **Statistical Framing:** Strictly frequentist / distribution-free; no Gaussian interval assumptions and no Bayesian priors or MCMC.
- **Version Control:** Local `.rds` caches and LaTeX build intermediates are excluded via `.gitignore`; scripts, CSVs, PNGs, `README.md`, and `executive_briefing.pdf` are tracked.

---
**Author:** Alexander Van Voorhis, MBA, MS Data Analytics

