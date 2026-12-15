# Pricing Weather Derivatives for Rome

**How much should a contract on Rome's winter temperature cost?**

Rome has no exchange-listed weather contract. This project builds, from raw station data, a complete pricing model for a Heating Degree Day (HDD) contract on Roma Ciampino airport for winter 2026/27. It covers data reconstruction, a stochastic temperature model, Monte Carlo simulation, pricing of futures and options, and an out-of-sample validation against the burn-analysis method used in practice.

| Notebook | What it does | |
|---|---|---|
| [01 – Data](notebooks/01_data.ipynb) | Downloads 75 years of temperatures, fills the gaps of the official archive with validated hourly reports | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/stefanob19/Rome-weather-derivatives/blob/main/notebooks/01_data.ipynb) |
| [02 – Exploratory analysis](notebooks/02_eda.ipynb) | Trend, seasonality, persistence, seasonal volatility, distribution of shocks | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/stefanob19/Rome-weather-derivatives/blob/main/notebooks/02_eda.ipynb) |
| [03 – Model](notebooks/03_model.ipynb) | Estimates the seasonal mean-reverting (Ornstein–Uhlenbeck) model | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/stefanob19/Rome-weather-derivatives/blob/main/notebooks/03_model.ipynb) |
| [04 – Monte Carlo](notebooks/04_monte_carlo.ipynb) | Simulates 100,000 winters, with antithetic variates and an exact analytical check | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/stefanob19/Rome-weather-derivatives/blob/main/notebooks/04_monte_carlo.ipynb) |
| [05 – Pricing](notebooks/05_pricing.ipynb) | Futures, calls and puts; comparison with burn analysis; a hedging case study | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/stefanob19/Rome-weather-derivatives/blob/main/notebooks/05_pricing.ipynb) |
| [06 – Validation](notebooks/06_validation.ipynb) | Walk-forward backtest, model selection, sensitivity analysis, tail check | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/stefanob19/Rome-weather-derivatives/blob/main/notebooks/06_validation.ipynb) |

---

## Key results

**Winter 2026/27, priced on 31 October 2026** (no look-ahead: model estimated only on data available that day; €20 per HDD point, undiscounted)

| | Value |
|---|---|
| HDD future | **1,023 HDD** (≈ €20,460 per contract) |
| Standard deviation of the index | 100 HDD (≈ €2,000) |
| Call, strike 1,100 HDD | €252 |
| Put, strike 1,000 HDD | €588 |

| Strike (HDD) | 900 | 950 | 1,000 | 1,050 | 1,100 |
|---|---|---|---|---|---|
| Call (€) | 2,560 | 1,726 | 1,046 | 556 | 252 |
| Put (€) | 102 | 268 | 588 | 1,097 | 1,793 |

Main findings:

- **Rome's winters are getting milder, and faster than before.** Warming at Ciampino is +0.23 °C per decade since 1951, +0.57 since 1980 and about +1.0 over 2005–2026. The average season had 1,317 HDD in 1951–1998 and 1,171 in 2005–2025 (Welch t = 4.6, p < 0.001).
- **Burn analysis is badly biased.** Pricing on the 2005–2025 seasons gives a future of 1,171 HDD and a call (K = 1,100) of about €1,870, more than **seven times** the model value. The put (K = 1,000) comes out at about €90 instead of €588. Detrending the history removes most of the bias in the future but leaves option prices noisy.
- **Out-of-sample, the model beats burn analysis.** On 14 winters (2012–2025), each forecast using only past data, the chosen model has an RMSE of 84 HDD, against 99 for detrended burn and 116 for burn on the last 10 seasons.
- **The Gaussian assumption is harmless here.** Winter shocks are close to normal, and re-simulating with the historical shocks changes option prices by less than €10.

![HDD per season](figures/hdd_per_season.png)

---

## 1. Data: reconstructing the record

A weather contract settles on one station's daily maximum and minimum, with $T_t = (T^{max}_t + T^{min}_t)/2$ and $HDD_t = \max(0, 18 - T_t)$.

- NOAA's **GHCN-Daily** series for Ciampino (WMO 16239) is excellent until 1998, then has large holes (1999 and 2016 entirely missing), and its last observation was in August 2025.
- Through **Meteostat** we combined it with daily values derived from the airport's **hourly reports** (ISD-Lite, GHCN-Hourly, METAR), excluding all model or reanalysis data.
- Hourly-derived values were **validated before use**:
  - against official values, the hourly-derived mid-point has a bias of −0.01 °C. The maximum comes out 0.4 °C too low and the minimum 0.4 °C too high, and the two errors cancel;
  - a controlled experiment on recent years, keeping only one reading every 3 or 6 hours, shows that **3-hourly** reports are unbiased (−0.01 °C), while **6-hourly** ones are not (+0.19 °C, about +30 HDD per season). Only days with a reading in all eight 3-hour windows are accepted.
- Result: an estimation sample from 2005 to December 2026 (8,018 days, 97.9% real observations), plus the 1951–1998 record for the long-run trend.

## 2. The temperature model

$$T_t = m(t) + X_t, \qquad X_t = \varphi\,X_{t-1} + \sigma(t)\,z_t, \qquad z_t \sim N(0,1)$$

- $m(t)$ is a linear trend plus three annual Fourier harmonics (chosen by BIC). The coldest day of the normal year is 15 January (8.5 °C), and 204 days a year are normally below 18 °C.
- $X_t$ is an AR(1), the daily version of an **Ornstein–Uhlenbeck** process ($\kappa = -\ln\varphi$). It is estimated on consecutive **official** days only: hourly-derived days carry measurement noise that causes **attenuation bias** (φ = 0.773 on all days versus 0.794 on official days). The half-life of an anomaly is 3 days.
- $\sigma(t)$ is a Fourier series fitted to the squared shocks. It peaks on 23 December (1.85 °C) and is lowest in mid-August (1.05 °C).
- An AR(3), preferred by BIC on all days, turns out to be mostly an artefact of measurement noise: on official days the extra lags almost vanish.

![Seasonal cycle](figures/seasonal_cycle.png)
![Seasonal volatility](figures/sigma_t.png)

## 3. Monte Carlo

- 100,000 winters, vectorised over paths, with **antithetic variates**: the standard error of the expected index falls 576-fold for the same number of paths.
- The simulator matches an **exact formula** for the mean and variance of the seasonal sum of anomalies under the AR(1) (std 99.5 exact vs 98.2 simulated). The small gap comes from the days above 18 °C, which the contract counts as zero.
- The season can be valued **at inception** (31 October) or **mid-season**, combining the observed HDDs with simulation of the remaining days (mark-to-market).

![Monte Carlo](figures/mc_winter_2026.png)
*(Baseline model with the long-run trend, notebook 04; the final model is shifted about 34 HDD lower.)*

## 4. Pricing

Temperature cannot be traded, so weather options cannot be replicated. The market is **incomplete**, and no-arbitrage alone does not give a unique price. We use the discounted expected payoff under the model as the fair value, plus an explicit risk premium for the seller (standard deviation principle). Prices are checked against put–call parity, which holds exactly, and against the **Bachelier** (normal) formula, which agrees within €2.

A worked example in notebook 05 follows a Rome gas distributor that buys a put to hedge a mild winter. It covers the fair value, the seller's quote, the seller's 99% VaR, and how the value of the hedge changes as the season unfolds.

## 5. Validation

**Walk-forward backtest.** For each winter from 2012/13 to 2025/26, the model is re-estimated using only data up to the previous 31 October.

The first specification (slope fixed at the 1980+ rate, level anchored to the last 10 years) was more accurate than burn analysis. However, it forecast winters 55 HDD too cold on average (t = −2.6), because recent warming has been faster than the long-run rate. Rather than picking the variant that "fixes" this, we fixed a rule in advance: **choose the candidate with the lowest out-of-sample RMSE**.

| Candidate | Bias (HDD) | RMSE (HDD) |
|---|---|---|
| **Trend estimated in sample** (chosen) | −32 | **83.7** |
| Level on last 5 years | −46 | 88.4 |
| Baseline: trend since 1980, level on 10 years | −55 | 94.1 |
| Trend since 1990 | −59 | 96.2 |
| Level on last 15 years | −61 | 97.8 |

The initial choice of a long-run trend was reasonable *a priori*. The out-of-sample test showed that recent warming predicted Rome's winters better, so the model follows the evidence.

![Backtest](figures/backtest.png)
*(Backtest of the baseline specification against burn analysis.)*

**Sensitivity.** The choice of the level window is the decision that moves the price most. AR order and the volatility estimate move the future by about 1 HDD, but they do affect option prices through the standard deviation.

![Sensitivity](figures/sensitivity.png)

**Calibration of uncertainty.** The 90% intervals covered 93% of outcomes and the 50% intervals exactly 50%. Standardised errors have a standard deviation of about 0.8, so the model slightly overstates the risk of the index. With 14 seasons this is not statistically conclusive.

## Limitations

- **Trend extrapolation.** The chosen model extrapolates the recent warming rate (about 1 °C per decade). If warming slows, it will underestimate HDD and underprice calls.
- **Short validation sample.** Fourteen out-of-sample winters can reveal large errors, not subtle ones.
- **Risk premium.** No market prices exist for Rome to calibrate it, so the λ used in notebook 05 is illustrative.
- **Settlement data and basis risk.** A real contract would settle on the official Italian Air Force (Aeronautica Militare) record. Our recent data are partly reconstructed from hourly reports, which can differ by a few tenths of a degree on single days.

## How to run

Open any notebook in Google Colab with the badges above. Notebook 01 downloads the data; every later notebook rebuilds the files it needs automatically if they are missing. Raw and processed data are not stored in the repository (see `.gitignore`).

## References

- Alaton, P., Djehiche, B. and Stillberger, D. (2002). On modelling and pricing weather derivatives. *Applied Mathematical Finance*, 9(1).
- Benth, F. E. and Šaltytė-Benth, J. (2007). The volatility of temperature and pricing of weather derivatives. *Quantitative Finance*, 7(5).
- Campbell, S. D. and Diebold, F. X. (2005). Weather forecasting for weather derivatives. *Journal of the American Statistical Association*, 100(469).
- Jewson, S. and Brix, A. (2005). *Weather Derivative Valuation: The Meteorological, Statistical, Financial and Mathematical Foundations*. Cambridge University Press.

---
*Developed with the assistance of an AI coding assistant; all modelling choices, validation and interpretation were reviewed and decided by the author.*
*Author: Stefano Benedetto  — project built in Python (pandas, statsmodels, NumPy) on Google Colab.*
Linkedin: www.linkedin.com/in/stefano-benedetto-a415613a7
