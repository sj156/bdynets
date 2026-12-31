# Four-model study reference

For installation, commands and output folders, open the guide for [Divvy](DIVVY.md), [PeMS](PEMS.md) or [Chicago](CHICAGO-NB.md).

## Methods

| Method | Likelihood | Network random effects |
| --- | --- | --- |
| `gls` | Poisson | No |
| `re` | Poisson | Yes |
| `nb-gls` | Negative binomial | No |
| `nb-re` | Negative binomial | Yes |

Divvy and PeMS support all four methods. Use `--methods=gls,re,nb-gls,nb-re` to select them explicitly. Chicago uses `chicago-nb.R` for both NB methods and the separate `chicago-workstations` bundle ([guide in the repository](../chicago-workstations/README.md)) for both Poisson methods.

Divvy runs all 32 jobs by default. These include four Bayesian fits, 19 count and reference jobs, and nine neural jobs. PeMS runs the four Bayesian fits by default. Both studies also accept these options.

| Option | Jobs selected |
| --- | --- |
| `--methods=counts` | [Reference forecasts, PNAR orders, ridge, lasso and restricted regressions](count/README.md) |
| `--methods=neural` | [MLP, STGCN and Graph WaveNet](neural/README.md) at seeds 20260911, 20260912 and 20260913 |
| `--methods=all` | All Bayesian and comparison jobs |

The four GLS models share the expanded sampler, adaptive prior, graph weighting, projected scale `log(2)/qnorm(.975)` and discount grid 0.90, 0.95, 0.98, 0.995. A wider grid had mixing problems in PeMS pilots. The NB likelihood uses the `epinow2` size prior. The RE models use mean-preserving network effects independent across time. AR persistence and additional common-component shrinkage are disabled. Divvy and PeMS use adaptive shrinkage toward static lag coefficients and innovation reference 0.95. Chicago leaves both settings off.

## Data and forecast windows

The [manifest](data/manifest.csv) lists each panel, file checksum, fit period, online updates and evaluation window. All methods for a panel use the same inputs and scoring mask. Earlier observations can inform later forecasts. These windows were used in model development, so the evaluation is retrospective.

| Panel and fit seed | Fit, updates and evaluation | Predictors |
| --- | --- | --- |
| Divvy, 830200 | June–July 2026 fit, August forecasts. 24 routes, 4,032 cells. | Three-hour lags 1, 2, 3, 4, 8 and 56, time of day and weekday indicators. |
| PeMS, 831000 | Fit June 1–10, 2026. Update June 11, 12 and 15. Forecast June 16–18. 184 detectors, 51,544 valid cells. | Workday quarter-hour lags 1 and 480, clock harmonics and a five-workday past mean. |
| Chicago, 985000 | Fit 2012–15. Update in 2016. Forecast 2017. 552 sites, 6,624 cells. | Monthly lags 1 and 2, annual seasonality, trailing 12-month history and trend fixed at the final training value. |

Forecast seeds equal the fit seed plus 20,000. PeMS uses the supplied training values, including seven flagged June cells and fractional May historical predictors. The earlier May substitutions cannot be independently verified from these panels. All methods exclude the same 1,448 invalid evaluation cells.

### Divvy summer workdays

Only `--panels=divvy` is eligible. The three other Divvy files support data audits. The [calendar](data/divvy-calendar.csv) and [annual counts](data/divvy-workdays.csv) cover November 2025 through October 2026. The study excludes weekends and the observed dates of eleven recurring [US federal holidays](https://www.govinfo.gov/content/pkg/USCODE-2023-title5/pdf/USCODE-2023-title5-partIII-subpartE-chap61-subchapI-sec6103.pdf). The two excluded summer weekdays are June 19 and July 3. The study omits municipal and one-off closures from its holiday list.

| Stage | Eligible dates in 2026 | Workdays | Three-hour slots | Route counts |
| --- | --- | ---: | ---: | ---: |
| Estimate during tuning | June 1 – July 15 | 31 | 248 | 5,952 |
| Validate | July 16–31 | 12 | 96 | 2,304 |
| Final fit | June 1 – July 31 | 43 | 344 | 8,256 |
| Forecast | August 3–31 | 21 | 168 | 4,032 |

The [July split](data/divvy-calendar.csv) applies to PNAR selection, penalized regression and neural epoch selection. During tuning, fit transformations only on the first 248 slots. Refit selected methods on all 344 training slots. The four Bayesian models use all 344 directly. Keep parameters fixed during August and forecast each slot before assimilating that slot’s counts.

Count lags use the complete calendar before filtering eligible outcomes. Monday midnight uses Sunday 21:00 at lag one. A holiday or late-May date can also supply a lagged count. The dynamic state advances by one step per eligible slot. The seasonal reference averages the same slot on the previous five eligible workdays.

To check against the original archives or rebuild in a new directory, run the corresponding command from this folder. For a standalone bundle, append the absolute path to the original `divvy/workstation` folder as the last argument.

```sh
Rscript --vanilla verify-workdays.R
Rscript --vanilla build-workdays.R /path/to/new-directory
```

## Sampling and scheduling

| Full run | Per chain | Per model |
| --- | ---: | ---: |
| Sweeps | 23,000 | 184,000 |
| Warmup | 3,000 | 24,000 |
| Retained draws, no thinning | 20,000 | 160,000 |
| Forecast draws | 2,000 | 16,000 |

Each full model uses **eight chains**. The launcher checks physical cores, scheduler limits, Linux CPU affinity and container quotas. The optional `parallelly` R package adds Linux container checks. If capacity cannot be determined, one worker is used.

The number of simultaneous samplers depends on the total available allocation. The launcher groups adjacent Bayesian jobs and samples one model per eight available cores when the allocation is exactly divisible by eight. Other allocations use one model at a time.

| Available cores | Four pending models in default order |
| --- | --- |
| 8 | One at a time |
| 16 | Both Poisson models, then both NB models |
| 24 | Three together, then the last model |
| 32 or more in multiples of eight | All four together |

`--cores=N` sets the worker limit **per method**, defaulting to eight for full runs. Smaller values run the same eight chains in waves. Each chain uses one numerical thread. On a 16-core allocation, `--cores=4` still allows two models at once, each with up to four workers. To allow only one model at a time, set `MC_CORES=8` before launching. Changing either limit preserves seeds, chain IDs and checkpoint identity.

Simultaneous sampling requires local R sockets and enough RAM for all active models. Once a group finishes sampling, the launcher runs diagnostics, forecasts and scoring one model at a time. Count benchmarks respect the per-method worker limit. Neural jobs use one thread.

### Memory and disk

- Every 100 sweeps, each chain writes a checkpoint. Temporary copies during packing account for at most 200 retained iterations per chain.
- Rank diagnostics process up to 32 adjacent scalar traces per worker. R-hat and bulk ESS share the bulk rank transformation. Folded ranks and tail ESS are computed separately.
- Each chain contributes forecast positions 5, 15, …, 19,995. Each model has 100 blocks of 160 synchronized forecasts. A scoring worker reads up to 32 cells at once. Counts, rates, NB sizes and draw IDs remain on disk. The launcher verifies integrated Gaussian moments before saving summaries.
- Divvy caps the R vector heap at 2 GiB per process where supported. Native allocations and operating system caches use additional memory. If the system memory indicator falls below 15%, the launcher stops before the next heavy phase.
- Allow 17.0 GiB for Divvy, 76.2 GiB for PeMS or 69.6 GiB for Chicago NB, plus a 12 GiB reserve. The [rounded totals](README.md#step-1-choose-a-study) include temporary files before compression. The launcher checks each pending sampling batch plus one scratch area and a 12 GiB reserve. When space is tight, it credits verified completed fits or forecasts. Keep previous output files in place.

## Verification

These optional checks test the workflow. Use the full profile for scientific comparisons. Run each command from the `four-models` folder.

| Command | What it checks |
| --- | --- |
| `Rscript --vanilla verify.R --plan-only` | Data, masks, schedules, lags and draw indices without fitting |
| `Rscript --vanilla verify.R` | Four models on synthetic data with eight short chains, scoring, restarts and corruption detection |
| `Rscript --vanilla verify-pairs.R` | Identical draws, forecasts and scores with one or two concurrent samplers. Requires 16 available cores. Also exercises simulated 24- and 32-core schedules. |
| `Rscript --vanilla verify-diagnostics.R` | Batched trace reads and NB size indexing |
| `Rscript --vanilla verify-efficiency.R` | Synchronized scoring, partial restart and rejection of damaged results |
| `Rscript --vanilla count/check.R` | Count benchmarks |
| `Rscript --vanilla verify-divvy-controls.R counts` | Synthetic count comparisons on the summer workday calendar |
| `Rscript --vanilla verify-divvy-controls.R neural` | One synthetic trial per architecture with [Python dependencies](neural/requirements.txt) |
| `Rscript --vanilla verify-launcher.R run-divvy` | A short real-data run, score checks and a second invocation to test reuse |

For the last command, substitute `run-pems` or `chicago-nb` as needed. An optional second argument selects an existing smoke output root. By default the test runs in a temporary directory. The `smoke` profile uses four chains with 16 warmup and 16 retained sweeps per chain. Four forecast draws per chain test the prediction path. Mixing warnings are expected.

## Recovery and results

The launcher verifies the bundled [bdynets source](engine/bdynets-0.3.0.9023.tar.gz) and installs it under the output root in `_library/`. Setup uses the dependencies already installed on the machine. The .9022 archive remains available for reproducibility. For an older job use the **original launcher revision**, R environment and absolute output path. Earlier ten-chain releases include `834474b` (.9023) and `3cbba1a` (.9022).

A queue lock protects the output folder. After a failure, fix the reported issue and repeat the run command. The launcher checks completed results, restores the sampler’s RNG state and reuses verified diagnostic, forecast and score batches. Editing only `metrics.R`, `diagnostics.R` or `stream.R` allows compatible fits to be reused. Superseded outputs move to `history/`. A change to an unrelated competitor engine leaves Bayesian fits valid. Use a fresh root for changes to the fit engine, controls or data.

Each job has a folder under `full/`. Keep these files together.

| File or directory | Contents |
| --- | --- |
| `config.rds`, `fit.rds`, `chainstore/` | Job identity, fit and posterior checkpoints. New chunks use zstd where supported, with gzip fallback. Resume follows the saved codec. |
| `diagnostics/`, `forecast/` | Trace summaries and forecast blocks. Each NB block is checked against an independent index of draw IDs and sizes. |
| `scores/` | Score batches verified against the ordered forecast hashes, observations, mask and scoring code. Each scratch file groups up to 16 tiles. |
| `result.rds`, `receipt.rds` | Results and the final checksum used to verify them. |

Use `result <- readRDS("path/to/result.rds")$result` in R. Inspect `result$metadata$wall_seconds` for cumulative phase times and `result$metadata$chain_seconds` for initialization and sampling times. A hard stop can lose the current phase’s last timing interval. The CSV in `full/reports/` shows the latest attempt. A report also lists pending and failed jobs.

Review R-hat above 1.01, bulk ESS below 400, tail ESS below 200, undefined diagnostics, unvisited discounts, cumulative discount mixing and between-chain forecast disagreement. An unvisited grid point may reflect either posterior concentration or poor mixing.

Compare posterior mean RMSE and median MAE separately. The CSV’s `MAE` uses the predictive mean. Cell NLPD and the lower median integrate conditional probabilities across sampled rates. CRPS and equal-tailed 95% intervals use empirical predictive counts. Network totals sum valid receivers within each synchronized draw. Assess coverage together with interval width, interval score and total CRPS.

## Chicago Poisson scoring

Run the [Chicago comparison](CHICAGO-NB.md#compare-all-four-chicago-models) from `four-models` after both Poisson jobs finish. The scorer reads the 16,000 forecast draws for each model and writes `chicago-poisson-scores.csv` without refitting.

```sh
Rscript --vanilla score-chicago.R --profile=full \
  --input="$HOME/bdynets-chicago-9023/one-mac-8chains" \
  --output="$HOME/chicago-poisson-scores-8chains" --cores=8
```

For split runs, replace the single input with `--input="$HOME/bdynets-chicago-9023/mac-mini-8chains" --input="$HOME/bdynets-chicago-9023/linux-8chains"` using the actual paths accessible to the scorer. Choose a new destination outside the input folders on a filesystem supporting symbolic links. Allow about 2.2 GB for scratch space.

The scorer also accepts verified older ten-chain Poisson forecasts from supported .9017 and .9023 launchers, including the Chicago release at `f7b59c8`. Both jobs must have the same chain count and forecast draw IDs. Keep earlier results separate from the eight-chain comparison.
