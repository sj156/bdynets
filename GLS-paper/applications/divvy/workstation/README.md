# Divvy weekday workstation benchmark

The archived label `adaptive` identifies **Pooled GLS**, the simplified working model.

## 1. Prepare the workstation

Use a full checkout of this repository. Run the commands below from its root in the same Bash terminal. On a first installation, install R, a C++17 toolchain and the R torch backend using the [paper environment instructions](../../../README.md#install-from-github). Both count archives and the October lag history are bundled.

```bash
# First checkout:
git clone https://github.com/sj156/bdynets.git
cd bdynets
# For an existing checkout, use cd ~/bdynets and git pull --ff-only instead.
Rscript GLS-paper/tools/divvy-case-study.R --action=data
```

## 2. Choose the results directory and plan both jobs

For a **fresh full run**, create a directory and save the path printed below. To **resume** a previous run, set `divvy_results` to its existing absolute results parent instead (for example, `divvy_results="$PWD/results"`). It should be the directory containing `divvy-summer/` and `divvy-summer-24h/`.

```bash
divvy_results=$(mktemp -d "$PWD/results-divvy-full-XXXXXX")
echo "$divvy_results"
gls_cores=20
competitor_cores=38

Rscript GLS-paper/tools/divvy-gls.R --action=plan --cores="$gls_cores" --results-dir="$divvy_results"
Rscript GLS-paper/tools/divvy-competitors.R --action=plan --cores="$competitor_cores" --results-dir="$divvy_results"
```

Both horizons run by default. The GLS command runs vanilla GLS and Pooled GLS for each of the one-step, annual retrospective and 24-hour analyses. A fresh production plan has three vanilla and three Pooled GLS fits. With the verified vanilla stages on the mounted MCMC drive, use this command to add just the three Pooled GLS fits.

```bash
Rscript GLS-paper/tools/divvy-gls.R --action=run --cores=10 --results-dir=/Volumes/MCMC/GLS
```

Ten cores run one fit at a time with ten concurrent chain processes. Saved vanilla stages keep their published package build and outputs. The launcher installs the checkout’s Pooled GLS sampler under `divvy-summer/adaptive-R-library/` and records package, data and fitting-source fingerprints. The Pooled GLS specification pools route intercepts and partially pools each calendar slope across routes. It uses the same calendar lags, train and test rows, graph, four-point discount grid, chain length and forecast origins as the corresponding vanilla fit. The summer comparisons use the frozen full-support projection, so Pooled GLS and its GLSS projection have identical forecasts. The annual retrospective selects its own descriptive DSS support. The Pooled GLS stages have separate checkpoints and completion records. Repeat the same command to continue an interrupted fit. The competitor plan shows **38 pending jobs per horizon**. If the annual and one-step analyses already finished, expect **0 of 2** and **0 of 38** pending under `divvy-summer/`. Plan checks the saved configuration, stage markers and key outputs. The budgets above allow 58 concurrent compute workers; reduce the two values so their sum fits your machine.

## 3. Run GLS and competitors, then build the report

```bash
Rscript GLS-paper/tools/divvy-gls.R --action=run --cores="$gls_cores" \
  --results-dir="$divvy_results" > "$divvy_results/gls.log" 2>&1 &
gls_pid=$!
Rscript GLS-paper/tools/divvy-competitors.R --action=run --cores="$competitor_cores" \
  --results-dir="$divvy_results" > "$divvy_results/competitors.log" 2>&1 &
competitors_pid=$!

gls_status=0
competitors_status=0
wait "$gls_pid" || gls_status=$?
wait "$competitors_pid" || competitors_status=$?
if [ "$gls_status" -eq 0 ] && [ "$competitors_status" -eq 0 ]; then
  Rscript GLS-paper/tools/divvy-case-study.R --action=report --results-dir="$divvy_results"
else
  echo "Check gls.log and competitors.log in $divvy_results, then resume using the same directory."
fi
```

To resume after interruption, wait for the earlier launchers to exit and repeat step 3 with the saved results path. GLSS checkpoints every 100 iterations. Completed competitor jobs are reused; an interrupted neural seed restarts. To regenerate tables later, run just the report command.

## 4. Read the results

Start with `divvy-summer/reports/both-horizons-comparison.csv`. Filter to `block = 0` for the whole-August comparison across all 4,032 observations. Blocks 1–3 show the three evaluation periods.

| Output under the results parent | Contents |
|---|---|
| `divvy-summer/gls/adaptive/annual/` | Pooled GLS annual smoothing, descriptive DSS support, per-chain process IDs and diagnostics |
| `divvy-summer/gls/adaptive/`, `divvy-summer-24h/gls/adaptive/` | Pooled GLS forecasts, posterior draw chunks and chain diagnostics |
| `reports/august-comparison-with-adaptive.csv` within each summer folder | Nine methods at that horizon, including the Pooled GLS/GLSS forecast |
| `divvy-summer/gls/vanilla/annual/` | Annual demand heatmap, smoothed coefficients, directed neighbor map, projection path and chain diagnostics |
| `divvy-summer/reports/august-comparison.csv` | One-step scores for GLSS and seven competitors |
| `divvy-summer-24h/reports/august-comparison.csv` | 24-hour scores for the same targets and methods |
| `divvy-summer/reports/both-horizons-comparison.csv` | All nine methods at both horizons, with whole-August and three block scores |
| `divvy-summer/reports/paired-mae*` | One-step GLSS–Graph WaveNet paired errors by workday, route and workday–route, plus a PDF |

**Data and periods.** The two included ZIPs are aggregate Divvy data. They contain the same 24 frozen OD pairs; the calendar data includes weekend observations, and the summer long table provides exact 3-hour clock lags. Pairs and geographic representatives were fixed in April 2020. Original data: https://divvy-tripdata.s3.amazonaws.com/index.html . Weekday holidays count as workdays. July 16–31 tunes neural epochs and benchmark settings on one-step count MAE after fitting through July 15. Batch competitor refits use 360, 416 and 472 weekday time bins before Aug 3, 12 and 21. Each block contains 56 origins and 24 OD targets. Rolling August scores cover 4,032 cells. Future target observations are excluded from parameter estimation and lag inputs at each forecast origin.

**Production settings.** Each GLSS parameter fit runs 10 reproducible chain-specific random loading starts, 50,000 iterations each, 25,000 warmup, thin 1 and 450 predictive draws. Other parameters retain the sampler's default initialization. The summer GLSS fit uses June–July data and rolls its factor through August; the weekday state advances after every scored slot. The summer six-lag fit retains the full-support multipliers selected by July validation.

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

Annual outputs are in gls/vanilla/annual/. seasonal-demand.pdf shows monthly departures by time slot. neighbor-effects.csv lists each eligible directed source–target–lag coefficient, posterior signed mean, uncertainty, RMS magnitude, projection multiplier and retained status. For descriptive sparsification, choose the smallest support on the package DSS path with at most 5% relative squared error in reconstructing the full fitted network contribution. This fixed tolerance is a descriptive choice. projection-path.csv gives the alternatives, and support-by-lag.csv gives their selected lag counts for the chosen solution. neighbor-map.pdf compares candidate and retained incoming routes to the busiest annual OD target. neighbor-ranks-by-chain.csv records each chain's three strongest incoming routes by coefficient RMS.

smoothed-theta.pdf and smoothed-theta.csv display the underlying posterior coefficient trajectories of the three strongest distinct candidate sources to that target, each at its strongest lag. Read their projection status in neighbor-effects.csv. Bands are pointwise 95% posterior intervals. Production summaries use 45 evenly spaced draws per chain. Associations are conditional on the candidate graph and seasonal specification. The summer comparison below uses its own fit and covers August workdays.

The two August comparison tables use the five Study 2 metrics on the same counts, including zeros: count MAE, count RMSE, inclusive 95% predictive coverage, mean interval width in counts, and mean negative log predictive probability in nats. GLSS and sa-PGSS use predictive count mixtures; regression and neural forecasts use plug-in Poisson laws. Neural summaries average each metric across seeds. Read coverage against 0.95 and compare width at similar coverage.

Once both groups finish with the same configuration, reports/august-comparison.csv collects all eight methods for August and its three scoring blocks.

## 24-hour forecast specification

Use the same two R entry points with `--horizon=24h`. Use `--horizon=one-step` for the primary analysis alone. The secondary GLSS launcher runs one summer fit. Both horizons use the bundled data, the same 168 August workday targets on 24 routes, and the same five metrics. Reports, checkpoints, configurations and completion markers for the secondary analysis live in the sibling directory `divvy-summer-24h/`. The joint table is `reports/august-comparison.csv` within that directory.

From the repository root, preview both full budgets:

```sh
Rscript GLS-paper/tools/divvy-gls.R --action=plan --horizon=24h --cores=10 --results-dir="$PWD/results"
Rscript GLS-paper/tools/divvy-competitors.R --action=plan --horizon=24h --cores=38 --results-dir="$PWD/results"
```

Use `--action=run` to execute or resume. GLSS runs ten randomly initialized loading chains of 50,000 iterations, with 25,000 warmup per chain and 450 predictive draws. Each neural model uses five seeds and selects its training duration on July validation MAE (up to 35 epochs per seed). The four regression jobs and 24 route filters use the primary budgets, including 100 tuning and 300 evaluation particles per sa-PGSS route.

Forecast horizons are measured between **slot ends**. A forecast can use the completed count from the slot exactly 24 hours before its target. The six-lag design uses target-relative clock lags 8, 9, 10, 11, 15 and 63, including weekend observations. Smaller autoregressions retain their order relative to the origin. Each batch fit uses only responses available by the first origin of its scoring block. This gives 257 training rows before late-July validation and 360, 409 and 465 before the three August blocks. GLSS learns parameters from June–July once, assimilates available workday responses, and propagates its state uncertainty over the intervening unobserved workday slots. sa-PGSS simulates intermediate counts. August outcomes enter scoring and become eligible for later origins once observed.
