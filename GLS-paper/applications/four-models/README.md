# Four matched count models

Run from this folder on macOS or Linux. The default action prints a plan. Only an explicit `--action=run` starts fitting. Each command works independently of the other machines.

## Divvy on one Mac

```sh
Rscript --vanilla run-divvy.R
Rscript --vanilla run-divvy.R --action=check
Rscript --vanilla run-divvy.R --action=run --cores=10
Rscript --vanilla run-divvy.R --action=report
```

The full queue fits four models for each of four months, one fit at a time. The monthly order is February, May, August and September 2026. Within a month the order is Poisson GLS (`gls`), Poisson RE-GLS (`re`), negative binomial GLS (`nb-gls`) and negative binomial RE-GLS (`nb-re`). The default output root is `~/bdynets-four-9022/run-divvy`. A different local disk can be selected with `--output=/absolute/path`. Keep the same path for checking, running, resuming and reporting.

Use `--panels=divvy` for August alone. Other identifiers are `winter`, `may` and `sep`. A comma-separated selection such as `--panels=winter,may` or `--methods=nb-gls,nb-re` preserves each job's inputs, seed and identity. Changing the order does not change the draws.

## MCMC and resources

| Quantity | Per chain | Per model and panel |
| --- | ---: | ---: |
| Concurrent chains | 1 | 10 |
| Warmup sweeps | 3,000 | 30,000 |
| Retained draws, thin = 1 | 20,000 | 200,000 |
| Draws used for forecasting | 2,000 | 20,000 |

Each chain has 23,000 sweeps. The ten workers each use one numerical library thread. Scheduled jobs need ten physical cores available. The launcher checks the worker allowance and the ten sampler process IDs. It completes the sampler, diagnostics, rolling prediction and scoring in sequence. Each phase uses at most ten workers. No competitor or other model runs in parallel with a fit.

- The sampler flushes every 100 sweeps. At a flush, the individual states and their packed copy represent at most 200 retained iterations per chain. The fitted object points to disk. Keep the chain files next to it.
- Rank diagnostics read one checkpoint per chain at a time and transpose scalar quantities to temporary disk files. Each worker computes diagnostics for a single scalar trace at a time. The full scalar trace is required for rank normalization and ESS. No worker loads the full history of parameter vectors.
- Forecasting selects positions 5, 15, …, 19,995 in each chain. Each block spans 200 retained iterations per chain and contains 20 selected forecasts per chain. All synchronized counts, rates, NB sizes and draw identifiers are kept. Integrated Gaussian moments are checked before saving their summaries. Each scoring worker reads up to 32 cells of scalar forecast traces. Exact mixture medians and log probabilities combine all blocks, with each NB size checked against the corresponding saved posterior draw.
- On Divvy the R vector heap limit is at most 2 GiB per process when R provides `mem.maxVSize`. Model matrices, interpreter memory, native allocations and OS caches are separate. When available, the launcher checks the macOS memory pressure percentage or Linux available memory before each heavy phase. Below 15% it stops at a phase boundary. These precautions cannot guarantee a system-wide RAM ceiling.
- Disk estimates for a fresh queue before compression, including the largest scratch phase, are about 79 GiB for Divvy, 95 GiB for PeMS and 87 GiB for the Chicago NB pair. Allow additional room for the OS and other work. Before each fit the launcher requires the estimated space for that job plus 12 GiB free. An interrupted fit is counted at full size when checking available space again. Previous results are never cleared to make room.

## Installation and verification

Use R 4.1 or later with make, a C++17 compiler and the following packages on the R library search path.

```r
install.packages(c("posterior","BayesLogit","digest","filelock","curl","data.table",
                   "ggplot2","jsonlite","magrittr","Rcpp","matrixStats"))
```

The [engine archive](engine/bdynets-0.3.0.9022.tar.gz) contains the complete R and C++ source, documentation and package tests for bdynets 0.3.0.9022. It is pinned independently of the original Chicago 0.3.0.9017 checkout so existing Chicago jobs can resume with unchanged signatures. Setup verifies the archive and builds a private, versioned library under the output root. No downloads are made. Use `tar -xzf engine/bdynets-0.3.0.9022.tar.gz -C /path/to/empty/folder` to inspect the source and its GLS guide.

```sh
Rscript --vanilla verify.R --plan-only
Rscript --vanilla verify.R
Rscript --vanilla count/check.R
```

The first check validates the data, application plans and forecast index schedules. The second also tests all four models with synthetic data and ten short chains, including checkpoint alignment, score calculations, restart and corruption detection. The third checks the count benchmarks. A launcher with `--profile=smoke --action=run` performs a separate short real-data test, with four chains, 16 warmup and 16 retained sweeps and four forecast draws per chain. Smoke results always carry warnings.

Run `Rscript --vanilla verify-launcher.R` to test the actual Divvy entry point in a clean R process with short chains. It checks diagnostic files, scores, forecast hashes and reuse of completed results. The optional first argument selects `run-pems` or `chicago-nb`. The optional second argument selects an existing smoke output root for a restart check. Omit it to exercise every step in a new temporary directory.

## Recovering and reviewing results

Repeat the same run command after interruption. A queue lock protects each output root. The launcher verifies completed results and forecast files, resumes matching MCMC checkpoints with their RNG states, and reuses completed diagnostic and prediction blocks. An error stops the queue. Mixing warnings are retained alongside scores. Use a fresh output root for changed code or data. Avoid simultaneous launches on the same machine.

Under the output root, `full/reports/` receives a new CSV per invocation, updated after every job. An explicit report lists pending or failed jobs as well. The per-job folder contains `config.rds`, `fit.rds`, `chainstore/`, `diagnostics/`, `forecast/`, `result.rds` and the final `receipt.rds`. Read `readRDS("path/to/result.rds")$result` for model controls, chain and discount checks, integrated means, synchronized forecast references, cell scores and network totals.

Compare posterior mean RMSE and median MAE separately. The MAE column refers to predictive means. Cell NLPD and the lower median integrate conditional Poisson or NB probabilities over sampled rates. CRPS and equal-tailed 95% intervals use empirical predictive counts. Each network draw sums valid receivers at one origin before scoring. Inspect width, interval score and total CRPS together with coverage. A larger coverage rate alone does not establish improved forecasts.

Check R-hat above 1.01, bulk ESS below 400, tail ESS below 200, undefined diagnostics, unvisited discounts, cumulative split mixing, predictive concentration and between-chain forecast disagreement. An unvisited grid point can reflect posterior concentration or poor exploration. A completed job does not resolve that distinction. These windows were used for model development and are retrospective.

## PeMS and Chicago

```sh
Rscript --vanilla run-pems.R --action=check
Rscript --vanilla run-pems.R --action=run
Rscript --vanilla chicago-nb.R --action=check
Rscript --vanilla chicago-nb.R --action=run
```

PeMS uses all four models on `pemsFull`. Chicago runs only the two NB models on the same 552-site 2017 panel as the original Poisson comparison. Each launcher writes to its own directory under `~/bdynets-four-9022`. Once both original Chicago Poisson jobs are complete, use their saved forecasts to apply the same scoring convention as the NB fits. The earlier Chicago report used a different numerical integration scheme for the marginals.

```sh
Rscript --vanilla score-chicago.R --input=~/bdynets-chicago/one-mac --output=~/chicago-poisson-scores --cores=10
```

Pass two `--input` flags for separate Chicago roots. The destination must be new, outside the input roots and on a local filesystem supporting symlinks. The script reads the old forecasts without refitting. It uses about 2.2 GB of temporary space.

## Frozen designs

The [manifest](data/manifest.csv) identifies every file, checksum, fit period, update period and evaluation period. All models within each panel share training data, graph, regressors, forecast origins, lag offsets and quality flags. Counts available at earlier origins can inform later forecasts. Tuning uses training observations only. The Poisson and NB controls share the expanded sampler, adaptive prior, graph weighting, projected scale `log(2)/qnorm(.975)` and discount grid 0.90, 0.95, 0.98, 0.995. The wider grid had mixing problems in PeMS pilots. NB uses the `epinow2` size prior. Only RE adds mean-preserving, independent-over-time network effects. Both AR persistence and additional common-component shrinkage are disabled.

| Panel | Fit and evaluation | Inputs |
| --- | --- | --- |
| Divvy | Prior two months, four weekday evaluation months, 24 routes and 16,128 valid cells in total | Three-hour offsets 1, 2, 3, 4, 8 and 56 on the calendar before weekday filtering. Time-of-day and weekday indicators. |
| PeMS | June 1–10, 2026 fit, June 11, 12 and 15 updates, June 16–18 forecasts, 184 detectors and 51,544 valid cells | Workday quarter-hour offsets 1 and 480, clock harmonics and a five-workday past mean. |
| Chicago | 2012–15 fit, 2016 updates, 2017 forecasts and 6,624 cells | Monthly offsets 1 and 2, annual seasonality, trailing 12-month history and trend held at the final training value. |

Divvy and PeMS use adaptive shrinkage toward static lag coefficients and innovation reference 0.95. Chicago retains the original settings with neither option. PeMS uses the supplied processed training values, including seven flagged June training cells and fractional May historical predictors. All 1,448 invalid evaluation cells are excluded consistently. The earlier May substitutions cannot be independently verified from these panels.

The common fit seeds are 830100, 830500, 830200 and 830600 in Divvy month order, 831000 for PeMS and 985000 for Chicago. Forecast seeds add 20000. For separate comparator runs on Divvy or PeMS, use `--methods=counts` for the reference forecasts, all PNAR orders, ridge, lasso and restricted regressions. Use `--methods=neural` for MLP, STGCN and Graph WaveNet at three fixed seeds, or `--methods=all` to include all competitors. Only the neural runs require [Python dependencies](neural/requirements.txt) via `BDYNETS_PYTHON`. See the [count](count/README.md) and [neural](neural/README.md) guides.
