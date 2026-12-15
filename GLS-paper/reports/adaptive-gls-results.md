# Adaptive GLS simulation results

Snapshot on 15 December 2026 (Shanghai time). The full directed-grid study is complete. Across its paired-panel designs, adaptive continuous GLS reduced mean count MAE from 3.272 to 3.254. In the surge study, network GLS also had lower average count MAE than own-only GLS on the 150 panels with both fits complete. Surge interval coverage remains below the nominal 95%.

## Run status

| Study | Complete / planned | Paused mid-fit | Still to start |
|---|---:|---:|---:|
| 2 · Directed grid | 270 / 270 | 0 | 0 |
| 3 · Surges | 325 / 400 | 25 | 50 |
| 4 · Sign reversal | 0 / 200 | 0 | 200 |
| **Total** | **595 / 870** | **25** | **250** |

The reported run used four chains per fit, 15,000 iterations per chain, 5,000 burn-in and thinning of one (40,000 retained draws per completed fit). The disk guard froze the job at 04:00 on 15 December with 39.97 GiB free. Study 2 occupied 253 GiB and Study 3 occupied 162 GiB. Finishing Studies 3 and 4 requires additional free space, re-arming the guard and resuming the paused job.

## Study 2 · Directed-grid forecasts

Each row averages held-out metrics across matched replicate, condition and specification combinations. Each signal row covers 30 fits (three strengths × ten replicates). Each paired-panel row covers 240 (eight conditions × three specifications × ten replicates). The vanilla scores come from the frozen comparison bundle. The adaptive rows use the hierarchical calendar specification. The DSS projection uses the same posterior as its continuous fit and selects a sparse decision by the paired one-standard-error rule.

| Design | Decision | Model | Count MAE | Count RMSE | Mean NLL | 95% coverage | Mean width |
|---|---|---|---|---|---|---|---|
| Paired | Continuous | adaptive | 3.254 | 4.142 | 2.803 | 95.87% | 15.616 |
| Paired | Continuous | vanilla | 3.272 | 4.170 | 2.809 | 95.78% | 15.650 |
| Paired | DSS (1 SE) | adaptive | 3.264 | 4.157 | 2.807 | 95.79% | 15.609 |
| Paired | DSS (1 SE) | vanilla | 3.287 | 4.194 | 2.815 | 95.65% | 15.640 |
| Signal | Continuous | adaptive | 3.208 | 4.183 | 2.781 | 95.99% | 15.469 |
| Signal | Continuous | vanilla | 3.214 | 4.212 | 2.782 | 96.04% | 15.521 |
| Signal | DSS (1 SE) | adaptive | 3.207 | 4.180 | 2.781 | 95.96% | 15.429 |
| Signal | DSS (1 SE) | vanilla | 3.214 | 4.210 | 2.782 | 95.93% | 15.423 |

Lower count errors and lower mean negative log probability (NLL) indicate better forecasts. Across these four design-by-decision summaries, adaptive GLS reduced all three losses. The largest mean MAE reduction was 0.023 counts for paired-panel DSS. Coverage ranged from 95.65% to 96.04% across the eight rows. The reported RMSEs are means of replicate-level RMSEs.

## Study 3 · Interim surge forecasts

The 325 completed fits comprise 175 own-only fits and 150 network fits. The table compares methods on the same 150 panels (50 replicates in each of three scenarios), using the full held-out window and equal panel weights. The local-on/transmit-on scenario has 25 completed own-only fits and no completed network fits. It is excluded from the comparison until matched results are available.

| Method | Count MAE | Intensity RMSE | Deviance | Log score | 95% coverage | Mean width |
|---|---|---|---|---|---|---|
| gls | 10.245 | 10.457 | 2.017 | -4.104 | 87.42% | 37.456 |
| gls-dss | 10.091 | 10.133 | 1.957 | -4.094 | 87.55% | 37.153 |
| gls-own | 10.509 | 10.749 | 2.105 | -4.171 | 85.89% | 37.120 |
| gls-own-dss | 10.507 | 10.747 | 2.104 | -4.171 | 85.88% | 37.111 |
| gls-own-tolerance | 10.507 | 10.747 | 2.104 | -4.171 | 85.89% | 37.110 |
| gls-tolerance | 10.082 | 10.112 | 1.953 | -4.094 | 87.54% | 37.138 |

All six rows use adaptive GLS. `gls` uses the network predictor set and `gls-own` uses own-series predictors. The suffixes identify DSS and tolerance-based projections of those fits. Higher log score is better in this table. Intensity RMSE measures error against the simulated intensity. On these panels, network DSS attained 87.55% coverage with mean interval width 37.15. The nominal interval level is 95%.

| Surge scenario | Matched panels | Network minus own-only MAE | SE across paired replicates |
|---|---|---|---|
| local-off-transmit-off | 50 | +0.082 | 0.004 |
| local-off-transmit-on | 50 | -1.206 | 0.009 |
| local-on-transmit-off | 50 | +0.332 | 0.011 |

Network GLS reduced MAE by 1.206 counts when transmission alone was active. Own-only GLS had lower MAE in the two completed transmission-off scenarios. Each difference is computed within a panel before averaging. A negative value favors network GLS. The standard error is the sample standard deviation of the paired differences divided by the square root of 50. These estimates cover the completed scenarios only.

## Data provenance

Bundle revision `c6e671d6a21e35408ae380ac10d4cdc313cd59e6`, specification `adaptive-hierarchical-calendar-v3`. Paths below are relative to the simulation bundle.

- Study 2 uses all 1,080 rows of `inputs/study2-directed-grid/reports/gls-family/forecast_by_replicate.csv`. The companion `adaptive_minus_vanilla_summary.csv` gives paired differences, replicate counts and Monte Carlo standard errors by condition, specification and decision.
- Study 3 uses the `scores` tables from completed `job.rds` records under `inputs/study3/adaptive/03-surges/`, filtered to `window == "all"` and matched by scenario and replicate. The projections share their parent fit and do not add to the fit count.
- Study 4 has no completed adaptive fits. Chain convergence diagnostics were outside this forecast-metric summary.
