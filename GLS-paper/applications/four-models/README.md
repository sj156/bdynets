# Four matched count models

Run from this folder on macOS or Linux. The default action prints a plan. Only an explicit `--action=run` starts fitting. Each command works independently of the other machines.

## Divvy on one Mac

The formal queue is restricted to June through August 2026. It runs Poisson GLS (`gls`), Poisson RE-GLS (`re`), negative binomial GLS (`nb-gls`) and negative binomial RE-GLS (`nb-re`), followed by 19 reference and count jobs and nine neural jobs. Each of the three neural methods runs at three fixed seeds. The queue has 32 jobs. On a 16-core machine the launcher automatically pairs the two Poisson samplers, followed by the two NB samplers. Install the R dependencies below and set `BDYNETS_PYTHON` to an interpreter with [NumPy and PyTorch](neural/requirements.txt).

```sh
Rscript --vanilla run-divvy.R --action=plan
Rscript --vanilla run-divvy.R --action=check
Rscript --vanilla run-divvy.R --action=run
Rscript --vanilla run-divvy.R --action=report
```

The full Divvy default is `--methods=all`. Use `--methods=gls,re,nb-gls,nb-re` for the four Bayesian fits alone. The smoke profile defaults to those four fits. Only `--panels=divvy` is accepted. The new output root is `~/bdynets-four-9023/divvy-summer-workdays-8chains`. Use the same local `--output=/absolute/path` for checking, running, resuming and reporting. Keep the original source with any older outputs because job signatures include the shared launcher code.

### Divvy calendar and forecast origins

| Stage | Eligible dates in 2026 | Workdays | Three-hour slots | Route counts |
| --- | --- | ---: | ---: | ---: |
| Estimate during tuning | June 1 – July 15 | 31 | 248 | 5,952 |
| Validate | July 16–31 | 12 | 96 | 2,304 |
| Final fit | June 1 – July 31 | 43 | 344 | 8,256 |
| Forecast evaluation | August 3–31 | 21 | 168 | 4,032 |

The [calendar](data/divvy-calendar.csv) marks weekdays, observed holidays and each summer date’s role. Exclude weekends and the eleven recurring U.S. federal holidays observed on a Monday–Friday schedule under [5 USC 6103](https://www.govinfo.gov/content/pkg/USCODE-2023-title5/pdf/USCODE-2023-title5-partIII-subpartE-chap61-subchapI-sec6103.pdf). The summer exclusions are Friday June 19 and Friday July 3, the observed date for July 4. This definition omits municipal and one-off closures. The [annual workday file](data/divvy-workdays.csv) covers November 2025 through October 2026. The other three Divvy panels in the manifest are retained for data audits only.

Use the [manuscript’s late-July validation dates](../divvy/study/DESIGN.md) for PNAR selection, penalized regression and neural epoch selection. Fit transformations on the estimation prefix during tuning. Refit selected models on all June–July workdays. Fixed specifications, including the four Bayesian models, use the entire final fit period directly. Keep model parameters fixed in August. Forecast all 24 routes one step ahead before assimilating each observed slot. This previously inspected evaluation period is retrospective.

Form count lags on the complete calendar before filtering target dates. A Sunday evening, a holiday or a date in late May can provide a previously observed count at the specified offset. For example, Monday midnight uses Sunday 21:00 at lag one. The dynamic state advances per eligible slot. The seasonal reference averages the same slot on the last five eligible workdays.

In a repository checkout, verify the cleaned files against both original archives or rebuild in an unused directory. A standalone bundle needs the path to the original `divvy/workstation` directory as the final argument for these two commands only.

```sh
Rscript --vanilla verify-workdays.R
Rscript --vanilla build-workdays.R /path/to/new-directory
```

## MCMC and resources

Full Divvy, PeMS and Chicago NB fits use eight chains per Bayesian model. Use one launcher per machine. The launcher detects available cores and prints its schedule before starting.

`--cores=N` sets the maximum workers for **one method**. The default is eight for a full run. A lower setting runs the same eight chains in waves. The sampler starts at most one worker per chain. Diagnostics, forecasts, scoring and the count benchmarks each respect the per-method limit. Neural jobs use one CPU thread.

| Available cores | Simultaneous samplers with four models pending |
| ---: | ---: |
| 8 | 1 |
| 16 | 2 |
| 24 | 3, then 1 |
| 32 or more, in multiples of 8 | 4 |

The launcher uses one fit per eight available cores when the allocation is an exact multiple of eight. Other allocations use one fit at a time. Only adjacent Bayesian models can sample together, up to the number selected. All samplers in a group finish before diagnostics, rolling forecasts and scoring proceed one model at a time. Competitors run separately.

The launcher checks physical cores, CPU affinity on Linux and scheduler limits. The optional `parallelly` package adds Linux container checks. If there is no usable capacity information it falls back to one worker. Concurrent sampling requires local R sockets and holds multiple models in RAM. To cap the total allocation on a memory-constrained workstation, set `MC_CORES=8` in the environment before launching. Changing the allocation or per-method limit preserves the model seeds, chain IDs and checkpoint identity.

| Quantity | Per chain | Per model and panel |
| --- | ---: | ---: |
| Chains | 1 | 8 |
| Warmup sweeps | 3,000 | 24,000 |
| Retained draws, thin = 1 | 20,000 | 160,000 |
| Draws used for forecasting | 2,000 | 16,000 |

Each chain has 23,000 sweeps. There is no thinning.

- The sampler flushes every 100 sweeps. At a flush, the individual states and their packed copy represent at most 200 retained iterations per chain. The fitted object points to disk. Keep the chain files next to it.
- Rank diagnostics read one checkpoint per chain at a time and transpose scalar quantities to temporary disk files. Each worker reads up to 32 adjacent scalar traces and shares the bulk rank transform between R-hat and ESS. Folded ranks and tail ESS are still computed separately. The full scalar trace is required for rank normalization and ESS. No worker loads the full history of parameter vectors.
- Forecasting selects positions 5, 15, …, 19,995 in each chain. Each block spans 200 retained iterations per chain and contains 20 selected forecasts per chain, giving 100 blocks of 160 forecasts per model. All synchronized counts, rates, NB sizes and draw identifiers are kept. Integrated Gaussian moments are checked before saving their summaries. Each scoring worker reads up to 32 cells of scalar forecast traces. Exact mixture medians and log probabilities combine all blocks, with each NB size checked against the corresponding saved posterior draw.
- On Divvy the R vector heap limit is at most 2 GiB per process when R provides `mem.maxVSize`. Model matrices, interpreter memory, native allocations and OS caches are separate. When available, the launcher checks the macOS memory pressure percentage or Linux available memory before each heavy phase. Below 15% it stops at a phase boundary. These precautions cannot guarantee a system-wide RAM ceiling.
- Disk estimates for a fresh queue before compression, including the largest scratch phase, are about 17.0 GiB for the four Divvy fits, 76.2 GiB for PeMS and 69.6 GiB for the Chicago NB pair. Allow additional room for the OS and other work. Before starting a sampling batch, the launcher requires space for all pending fits in the batch, one post-processing scratch area and a 12 GiB reserve. When space is tight, the guard credits a completed fit or forecast only after verifying its stage key, manifest and file checksums. It continues to reserve scratch space and the full safety margin. Previous results are never cleared to make room.

## Installation and verification

Use R 4.1 or later with make, a C++17 compiler and the following packages on the R library search path.

```r
install.packages(c("posterior","BayesLogit","digest","filelock","curl","data.table",
                   "ggplot2","jsonlite","magrittr","Rcpp","matrixStats"))
```

The [engine archive](engine/bdynets-0.3.0.9023.tar.gz) contains the complete R and C++ source, documentation and package tests for bdynets 0.3.0.9023. It matches the package sources in this revision. The .9022 archive is retained for reproducibility. Use the original launchers for older checkpoints, including the ten-chain releases at `834474b` (.9023) and `3cbba1a` (.9022). Setup verifies the archive and builds a private, versioned library under the output root. No downloads are made. Use `tar -xzf engine/bdynets-0.3.0.9023.tar.gz -C /path/to/empty/folder` to inspect the source and its GLS guide.

```sh
Rscript --vanilla verify.R --plan-only
Rscript --vanilla verify.R
Rscript --vanilla count/check.R
```

The first check validates the data, application plans and forecast index schedules. The second also tests all four models with synthetic data and eight short chains, including checkpoint alignment, score calculations, restart and corruption detection. The third checks the count benchmarks. A launcher with `--profile=smoke --action=run` performs a separate short real-data test, with four chains, 16 warmup and 16 retained sweeps and four forecast draws per chain. Smoke results always carry warnings.

On a machine with at least 16 available cores, run `Rscript --vanilla verify-pairs.R` to compare automatic scheduling under eight- and 16-core allocations on simulated data. It checks identical posterior chunks, forecast files, scores and restart. Simulated 24- and 32-core schedules also exercise three and four concurrent methods with two workers per method.

Use `Rscript --vanilla verify-divvy-controls.R counts` and `Rscript --vanilla verify-divvy-controls.R neural` to exercise the competitor pipelines with simulated counts on the summer clock. These tests check the validation rows, forecast dimensions and reuse of results. The neural check runs one seed per architecture.

Run `Rscript --vanilla verify-diagnostics.R` and `Rscript --vanilla verify-efficiency.R` to check trace batching, NB indexing, synchronized score calculation, partial restart and rejection of damaged results.

Run `Rscript --vanilla verify-launcher.R` to test the actual Divvy entry point in a clean R process with short chains. It checks diagnostic files, scores, forecast hashes and reuse of completed results. The optional first argument selects `run-pems` or `chicago-nb`. The optional second argument selects an existing smoke output root for a restart check. Omit it to exercise every step in a new temporary directory.

## Recovering and reviewing results

Repeat the same run command after interruption. A queue lock protects each output root. The launcher verifies completed results and forecast files, resumes matching MCMC checkpoints with their RNG states, and reuses completed diagnostic and prediction blocks. An error stops the queue. Mixing warnings are retained alongside scores. Changes to the fit engine, job controls or data require a fresh output root. The run action can reuse a verified Bayesian fit after changes to just `metrics.R`, `diagnostics.R` or `stream.R`. It moves incompatible outputs into the job’s `history/` folder before recomputing them. Editing a competitor engine leaves the Bayesian signatures unchanged. Use the automatic scheduling for simultaneous fits.

Diagnostics save the selected NB draw IDs and sizes in a checksummed index. Each new or resumed forecast block checks the exact size in draw order. Scoring groups up to 16 adjacent tiles per scratch file. Completed batches in `scores/` are verified against ordered forecast hashes, observations, the scoring mask, and score code. The four-model launcher recomputes missing batches after interruption and rejects altered files.

Read `result$metadata$wall_seconds` for cumulative phase times and `result$metadata$chain_seconds` for initialization and sampling times by chain. Phase times accumulate at phase exits, including caught errors. A process killed mid-phase can lose its last timing interval. The summary CSV reports the latest attempt. New posterior chunks use zstd on R builds that support it, falling back to gzip. Resume uses the codec recorded in the manifest. See the package GLS guide for forcing gzip when older readers are needed.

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

PeMS uses all four models on `pemsFull`. Chicago runs only the two NB models on the same 552-site 2017 panel as the original Poisson comparison. Their default output directories are `run-pems-8chains` and `chicago-nb-8chains` under `~/bdynets-four-9023`. The separate Chicago Poisson workstation and its scorer retain their original ten-chain design. Once both Chicago Poisson jobs are complete on .9017 or .9023, use their saved forecasts to apply the same scoring convention as the NB fits. The earlier Chicago report used a different numerical integration scheme for the marginals.

```sh
Rscript --vanilla score-chicago.R --input=~/bdynets-chicago-9023/one-mac --output=~/chicago-poisson-scores --cores=10
```

Pass two `--input` flags for separate Chicago roots. The destination must be new, outside the input roots and on a local filesystem supporting symlinks. The script reads the old forecasts without refitting. It uses about 2.2 GB of temporary space.

## Frozen designs

The [manifest](data/manifest.csv) identifies every file, checksum, fit period, update period and evaluation period. All models within each panel share training data, graph, regressors, forecast origins, lag offsets and quality flags. Counts available at earlier origins can inform later forecasts. Tuning uses training observations only. The Poisson and NB controls share the expanded sampler, adaptive prior, graph weighting, projected scale `log(2)/qnorm(.975)` and discount grid 0.90, 0.95, 0.98, 0.995. The wider grid had mixing problems in PeMS pilots. NB uses the `epinow2` size prior. Only RE adds mean-preserving, independent-over-time network effects. Both AR persistence and additional common-component shrinkage are disabled.

| Panel | Fit and evaluation | Inputs |
| --- | --- | --- |
| Divvy | June–July 2026 fit, August forecasts, 24 routes and 4,032 valid cells | Three-hour offsets 1, 2, 3, 4, 8 and 56 on the calendar before workday filtering. Time-of-day and weekday indicators. |
| PeMS | June 1–10, 2026 fit, June 11, 12 and 15 updates, June 16–18 forecasts, 184 detectors and 51,544 valid cells | Workday quarter-hour offsets 1 and 480, clock harmonics and a five-workday past mean. |
| Chicago | 2012–15 fit, 2016 updates, 2017 forecasts and 6,624 cells | Monthly offsets 1 and 2, annual seasonality, trailing 12-month history and trend held at the final training value. |

Divvy and PeMS use adaptive shrinkage toward static lag coefficients and innovation reference 0.95. Chicago retains the original settings with neither option. PeMS uses the supplied processed training values, including seven flagged June training cells and fractional May historical predictors. All 1,448 invalid evaluation cells are excluded consistently. The earlier May substitutions cannot be independently verified from these panels.

The common fit seeds are 830200 for Divvy, 831000 for PeMS and 985000 for Chicago. Forecast seeds add 20000. For separate comparator runs on Divvy or PeMS, use `--methods=counts` for the reference forecasts, all PNAR orders, ridge, lasso and restricted regressions. Use `--methods=neural` for MLP, STGCN and Graph WaveNet at three fixed seeds, or `--methods=all` to include all competitors. Only the neural runs require [Python dependencies](neural/requirements.txt) via `BDYNETS_PYTHON`. See the [count](count/README.md) and [neural](neural/README.md) guides.
