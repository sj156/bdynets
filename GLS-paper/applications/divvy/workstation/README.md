# Divvy weekday workstation benchmark

From the repository root, preview each workload. The default action is plan.

```sh
Rscript GLS-paper/tools/divvy-gls.R --action=plan --cores=12 --results-dir="$PWD/results"
Rscript GLS-paper/tools/divvy-competitors.R --action=plan --cores=12 --results-dir="$PWD/results"
```

Use `--action=run` to fit, `--action=data` to check the bundled panel, and `--action=report` to regenerate a group's score tables. For a pilot use `--profile=smoke` and a separate results parent. The full profile is the default. Outputs go under `divvy-summer/` and score tables under `divvy-summer/reports/`. The GLSS fit and its checkpoint are under `gls/`, alongside `competitors/` and `reports/`. Repeat the same run command to resume. GLSS checkpoints every 100 iterations. An interrupted neural seed restarts. Each group builds its pinned R package in its output-local library. First-time installation needs a C++17 toolchain and may need internet access.

**Data and periods.** The two included ZIPs are aggregate Divvy data. They contain the same 24 frozen OD pairs; the calendar panel includes weekend observations, and the summer long table provides exact 3-hour clock lags. Pairs and geographic representatives were fixed in April 2020. Original data: https://divvy-tripdata.s3.amazonaws.com/index.html . Weekday holidays count as workdays. July 16–31 tunes neural epochs and benchmark settings on one-step count MAE after fitting through July 15. Batch competitor refits use 360, 416 and 472 weekday time bins before Aug 3, 12 and 21. Each block contains 56 origins and 24 OD targets. Retrospective August scores cover 4,032 cells. Future target observations are excluded from parameter estimation and lag inputs at each forecast origin.

**Production settings.** Each GLSS parameter fit runs 10 reproducible chain-specific random loading starts, 50,000 iterations each, 25,000 warmup, thin 1 and 450 predictive draws. Other parameters retain the sampler's default initialization. The single GLSS fit uses June–July data and rolls its factor through August; the weekday state advances after every scored slot. The six-lag fit retains the full-support multipliers selected in the pilot.

| Method | Clock lags (3-hour slots) | Calendar and network inputs |
|---|---|---|
| GLSS | 1, 2, 3, 4, 8, 56 | Slot and weekday effects, own and adjacent OD histories |
| Graph WaveNet and STGCN | Same six | Same slot and weekday information and lagwise standardized log-count histories, using their respective graph operators |
| PNAR(1) | 1 | Slot and weekday, own and neighbor lag |
| PNAR(2) and ridge PNAR(2) | 1, 2 | Slot and weekday, own and neighbor lags |
| Threshold-NAR | 1 | Slot baseline, own and neighbor raw counts, neighbor threshold |
| sa-PGSS | Sequential counts | Per-OD latent intensity, updated after each observation |

Both neural methods use five seeds (20260911–15), select training duration by late-July count MAE (up to 35 epochs), then refit three times. Regression competitors use the same three cutoffs. The sa-PGSS filter updates continuously. Structural input restrictions above preserve the seven original competitors. All methods forecast the same 4,032 August OD/time cells.

Each command writes its own seed-level and aggregate CSVs (glss- or competitors- prefix) with results for all August and each block. Neural summaries average seed losses. The single GLSS fit uses 10 chains in total. Check chain diagnostics before interpreting production results.

## Retrospective case study and forecast comparison

The single GLSS fit smooths lag coefficients over the June–July training workdays. In gls/neighbor-effects.csv each row is a candidate directed source–target–lag relationship, including self effects. RMS coefficient measures magnitude per training-standardized log-count unit. The signed time-average and posterior interval distinguish direction from magnitude. The projection used full support, so these rankings describe relative strength among the allowed neighbors. They are neither inclusion probabilities nor causal effects.

For the busiest training OD target, smoothed-theta.pdf and smoothed-theta.csv show the three distinct incoming routes with largest posterior RMS coefficient at their strongest lag. The file neighbor-effects.csv maps route IDs to station names. The plot reconstructs each trajectory from the joint posterior factor and loading draws, with pointwise 95% intervals. Production summaries use 45 evenly spaced draws per chain. August observations enter only the prospective evaluation.

The two August comparison tables use the five Study 2 metrics on the same counts, including zeros: count MAE, count RMSE, inclusive 95% predictive coverage, mean interval width in counts, and mean negative log predictive probability in nats. GLSS and sa-PGSS use predictive count mixtures; regression and neural forecasts use plug-in Poisson laws. Neural summaries average each metric across seeds. Read coverage against 0.95 and compare width at similar coverage.

Once both groups finish with the same configuration, reports/august-comparison.csv collects all eight methods for August and its three scoring blocks.
