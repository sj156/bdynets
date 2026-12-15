# Orange County PeMS pilot · 12 detectors

Adaptive GLS reduced RMSE by **12.6%** and MAE by **11.2%** relative to vanilla GLS. Both errors were lower at every pilot detector and on each of the three test days. The pilot covers a fixed subset of the network, so these findings are preliminary.

## One-step forecasts, June 16–18, 2026

Both models forecast the same 3,455 valid 15-minute counts. One of the 3,456 possible observations failed the quality check.

| Model | RMSE | MAE | NLPD | 95% interval coverage | Mean width |
|---|---:|---:|---:|---:|---:|
| Vanilla GLS | 76.35 | 53.46 | 6.294 | 75.28% | 144.98 |
| Adaptive GLS | 66.73 | 47.48 | 5.963 | 77.54% | 137.24 |

RMSE, MAE and interval width are in vehicles per 15 minutes. Lower negative log predictive density (NLPD) indicates better predictive performance. Adaptive GLS had lower NLPD at 11 of 12 detectors. Its intervals were narrower and covered 2.26 percentage points more observations, but both models fell well short of the nominal 95% coverage.

| Date | Valid counts | Vanilla RMSE | Adaptive RMSE | Vanilla MAE | Adaptive MAE |
|---|---:|---:|---:|---:|---:|
| June 16 | 1,152 | 72.98 | 67.10 | 50.38 | 47.40 |
| June 17 | 1,152 | 71.49 | 63.63 | 50.97 | 44.43 |
| June 18 | 1,151 | 83.99 | 69.33 | 59.02 | 50.61 |

[Overall scores](comparison95.csv) · [By date](by_date.csv) · [By detector](by_station.csv) · [Data split](split.csv)

## Fit and limitations

The [pilot configuration](../README.md#reproduce-the-12-detector-pilot) at [revision c6e671d](https://github.com/sj156/bdynets/commit/c6e671d6a21e35408ae380ac10d4cdc313cd59e6) used eight training days and three validation days. Both models used lags 1 and 480. Adaptive GLS partially pooled calendar slopes across detectors and included the mean count at the same time over the preceding five workdays, transformed with log(1 + mean).

Each model ran three chains of 1,000 iterations with 500 warmup iterations per chain, leaving 1,500 retained draws. Forecasts used 300 predictive draws. The seed was 20260904.

| Network RMS diagnostic | Vanilla GLS | Adaptive GLS |
|---|---:|---:|
| R-hat | 2.903 | 1.021 |
| Bulk effective sample size | 3.5 | 138.8 |

The vanilla chains disagreed sharply on network RMS. Adaptive GLS mixed better on this measure, though the short pilot leaves uncertainty about convergence. The discount stayed at 0.2 in all three chains for both models. These diagnostics limit conclusions about network effects and the size of the forecast advantage.

[All chain diagnostics](diagnostics.csv)
