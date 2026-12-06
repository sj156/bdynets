# Divvy weekday workstation benchmark

## Run the whole case study

The default case study includes the annual retrospective GLSS analysis, **both** summer forecast comparisons (one step and 24 hours ahead), and the paired GLSS–Graph WaveNet one-step error report. Use a full bdynets checkout and run from its root. Both aggregate data archives, pre-period lag counts and the pinned sampler source are tracked. Use R, a C++17 toolchain and native R torch with LibTorch. For first-time setup, install R torch and its backend once before concurrent runs (`Rscript -e 'install.packages("torch",repos="https://cloud.r-project.org"); torch::install_torch()'` if missing).

```sh
Rscript GLS-paper/tools/divvy-case-study.R --action=plan --cores=106 --results-dir="$PWD/results"
Rscript GLS-paper/tools/divvy-case-study.R --action=run --cores=106 --results-dir="$PWD/results"
```

The single core budget covers all four launchers together. A fresh production run has up to 106 independent compute workers (20 + 38 for one-step including the annual fit, 10 + 38 for 24 hours). Set a smaller budget on a smaller machine. The orchestrator allocates fixed shares per wave; actual usage falls as jobs finish. The full profile is the default. Use the same absolute results parent to resume or a fresh parent to recompute. Before resuming, let any launcher already writing to that parent finish. Use `--action=report` to regenerate comparisons from completed fits or `--action=data` to check the bundled inputs. For a smoke test, add `--profile=smoke` and use a separate results parent.

| Output under the results parent | Contents |
|---|---|
| `divvy-summer/annual-gls/` | Annual demand heatmap, smoothed coefficients, directed neighbor map, projection path and chain diagnostics |
| `divvy-summer/reports/august-comparison.csv` | One-step scores for GLSS and seven competitors |
| `divvy-summer-24h/reports/august-comparison.csv` | 24-hour scores for the same targets and methods |
| `divvy-summer/reports/both-horizons-comparison.csv` | Both horizons in one table, with whole-August and three block scores |
| `divvy-summer/reports/paired-mae*` | One-step GLSS–Graph WaveNet paired errors by workday, route and workday–route, plus a PDF |

## Individual launcher commands

From the repository root, preview each workload. Both plan and run require an explicit positive `--cores=N` per launcher. The default action is plan. Run prints the same allocation before starting. Completed jobs are skipped when planning the worker pool.

```sh
Rscript GLS-paper/tools/divvy-gls.R --action=plan --cores=20 --results-dir="$PWD/results"
Rscript GLS-paper/tools/divvy-competitors.R --action=plan --cores=38 --results-dir="$PWD/results"
```

The GLS command divides its core budget between the annual and summer fits, up to ten chains per fit. With one core it fits them sequentially. The competitor queue has four regression jobs, ten neural model/seed jobs, and 24 independent sa-PGSS route filters. Workers take the next available job as soon as they finish. Each job uses one computational thread. Running the two full commands concurrently with the budgets shown uses at most 20 + 38 = 58 compute workers on the workstation with 56 physical cores and 112 logical CPUs. This schedules every independent production job. To limit both commands together to 20, pass 12 and 8 respectively. Core limits are per command. A running launcher keeps the schedule with which it started.

Use `--action=run` to fit, `--action=data` to check the bundled data, and `--action=report` to regenerate a group's score tables. For a pilot use `--profile=smoke` and a separate results parent. The full profile is the default. Outputs go under `divvy-summer/` and score tables under `divvy-summer/reports/`. The annual fit and its checkpoint are under `annual-gls/`, and the summer fit is under `gls/`, alongside `competitors/` and `reports/`. Repeat the same run command to resume. GLSS checkpoints every 100 iterations. An interrupted neural seed restarts. Each group builds its pinned R package in its output-local library. First-time installation needs a C++17 toolchain and may need internet access.

**Data and periods.** The two included ZIPs are aggregate Divvy data. They contain the same 24 frozen OD pairs; the calendar data includes weekend observations, and the summer long table provides exact 3-hour clock lags. Pairs and geographic representatives were fixed in April 2020. Original data: https://divvy-tripdata.s3.amazonaws.com/index.html . Weekday holidays count as workdays. July 16–31 tunes neural epochs and benchmark settings on one-step count MAE after fitting through July 15. Batch competitor refits use 360, 416 and 472 weekday time bins before Aug 3, 12 and 21. Each block contains 56 origins and 24 OD targets. Rolling August scores cover 4,032 cells. Future target observations are excluded from parameter estimation and lag inputs at each forecast origin.

**Production settings.** Each GLSS parameter fit runs 10 reproducible chain-specific random loading starts, 50,000 iterations each, 25,000 warmup, thin 1 and 450 predictive draws. Other parameters retain the sampler's default initialization. The summer GLSS fit uses June–July data and rolls its factor through August; the weekday state advances after every scored slot. The summer six-lag fit retains the full-support multipliers selected in the pilot.

| Method | Clock lags (3-hour slots) | Calendar and network inputs |
|---|---|---|
| GLSS | 1, 2, 3, 4, 8, 56 | Slot and weekday effects, own and adjacent OD histories |
| Graph WaveNet and STGCN | Same six | Same slot and weekday information and lagwise standardized log-count histories, using their respective graph operators |
| PNAR(1) | 1 | Slot and weekday, own and neighbor lag |
| PNAR(2) and ridge PNAR(2) | 1, 2 | Slot and weekday, own and neighbor lags |
| Threshold-NAR | 1 | Slot baseline, own and neighbor raw counts, neighbor threshold |
| sa-PGSS | Sequential counts | Per-OD latent intensity, updated after each observation |

Both neural methods use five seeds (20260911–15), select training duration by late-July count MAE (up to 35 epochs), then refit three times. Regression competitors use the same three cutoffs. The sa-PGSS filter updates continuously. Structural input restrictions above preserve the seven original competitors. All methods forecast the same 4,032 August OD/time cells.

Each command writes its own seed-level and aggregate CSVs (glss- or competitors- prefix) with results for all August and each block. Neural summaries average seed losses. The annual and summer fits each use 10 chains. Check chain diagnostics before interpreting production results.

## Retrospective case study and forecast comparison

The annual retrospective fit uses all 260 Monday–Friday dates from November 2025 through October 2026, including holidays (2,080 three-hour slots). Construct the six calendar lags before selecting weekdays. The bundled october-lag-history.csv supplies the preceding 56 observed slots and can be regenerated with `Rscript prepare-lag-history.R /path/to/202510-divvy-tripdata.zip /path/to/workstation`. Annual covariates include weekday, time slot, and one annual sine/cosine pair. All annual observations inform smoothing. The separate summer fit, preprocessing, tuning, and forecasting use only the summer design and its prescribed lag history.

Annual outputs are in annual-gls/. seasonal-demand.pdf shows monthly departures by time slot. neighbor-effects.csv lists each eligible directed source–target–lag coefficient, posterior signed mean, uncertainty, RMS magnitude, projection multiplier and retained status. For descriptive sparsification, choose the smallest support on the package DSS path with at most 5% relative squared error in reconstructing the full fitted network contribution. This fixed tolerance is a descriptive choice. projection-path.csv gives the alternatives, and support-by-lag.csv gives their selected lag counts for the chosen solution. neighbor-map.pdf compares candidate and retained incoming routes to the busiest annual OD target. neighbor-ranks-by-chain.csv records each chain's three strongest incoming routes by coefficient RMS.

smoothed-theta.pdf and smoothed-theta.csv display the underlying posterior coefficient trajectories of the three strongest distinct candidate sources to that target, each at its strongest lag. Read their projection status in neighbor-effects.csv. Bands are pointwise 95% posterior intervals. Production summaries use 45 evenly spaced draws per chain. Associations are conditional on the candidate graph and seasonal specification. The summer comparison below uses its own fit and covers August workdays.

The two August comparison tables use the five Study 2 metrics on the same counts, including zeros: count MAE, count RMSE, inclusive 95% predictive coverage, mean interval width in counts, and mean negative log predictive probability in nats. GLSS and sa-PGSS use predictive count mixtures; regression and neural forecasts use plug-in Poisson laws. Neural summaries average each metric across seeds. Read coverage against 0.95 and compare width at similar coverage.

Once both groups finish with the same configuration, reports/august-comparison.csv collects all eight methods for August and its three scoring blocks.

## 24-hour forecast specification

Use the same two R entry points with `--horizon=24h`. Omitting the option selects the primary one-step analysis and its annual retrospective fit. The secondary GLSS launcher runs one summer fit. Both horizons use the bundled data, the same 168 August workday targets on 24 routes, and the same five metrics. Reports, checkpoints, configurations and completion markers for the secondary analysis live in the sibling directory `divvy-summer-24h/`. The joint table is `reports/august-comparison.csv` within that directory.

From the repository root, preview both full budgets:

```sh
Rscript GLS-paper/tools/divvy-gls.R --action=plan --horizon=24h --cores=10 --results-dir="$PWD/results"
Rscript GLS-paper/tools/divvy-competitors.R --action=plan --horizon=24h --cores=38 --results-dir="$PWD/results"
```

Use `--action=run` to execute or resume. GLSS runs ten randomly initialized loading chains of 50,000 iterations, with 25,000 warmup per chain and 450 predictive draws. Each neural model uses five seeds and selects its training duration on July validation MAE (up to 35 epochs per seed). The four regression jobs and 24 route filters use the primary budgets, including 100 tuning and 300 evaluation particles per sa-PGSS route.

Forecast horizons are measured between **slot ends**. A forecast can use the completed count from the slot exactly 24 hours before its target. The six-lag design uses target-relative clock lags 8, 9, 10, 11, 15 and 63, including weekend observations. Smaller autoregressions retain their order relative to the origin. Each batch fit uses only responses available by the first origin of its scoring block. This gives 257 training rows before late-July validation and 360, 409 and 465 before the three August blocks. GLSS learns parameters from June–July once, assimilates available workday responses, and propagates its state uncertainty over the intervening unobserved workday slots. sa-PGSS simulates intermediate counts. August outcomes enter scoring and become eligible for later origins once observed.
