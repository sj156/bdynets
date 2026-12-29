# Study 4 — Recovery after a sign reversal

In this workflow `--model=adaptive` selects **Pooled GLS**, the simplified working model.

Can full-edge GLS recover relationships that reverse sign, and can GLSS remove
inactive edges while retaining the reversal and forecast accuracy? Study 4 uses
Wang et al.'s Setting (a), with 30 series and 450 responses. Two source series
drive 58 cross-series effects and two self effects; their signs reverse at
response 151. Counts used in the generating lag are capped at six. Training,
validation and testing contain 300, 75 and 75 observations.

## Matched reversal experiment

For the [publication run](experiments/04-sign-reversal/publication/README.md), compare a common reversal with a partial reversal at strength 0.25. This needs 50 matched pairs, one Pooled GLS fit per panel and no separate GLSS fits. A fresh run works with an empty output directory. The plan checks all strengths. By default only the 100 matched fits are required.

```sh
Rscript --vanilla GLS-paper/setup_environment.R
RESULTS="$PWD/results"
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=data --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=run --results-dir="$RESULTS" --cores=12
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=report --results-dir="$RESULTS" --cores=1
```

The sections below describe the original four-strength benchmark and its competitors.

## Output layout

`--results-dir` takes the parent of the four study directories. For example, `--results-dir="$PWD/results"` writes `results/study4-sign-reversal/rho-015/rep-001/data.rds`. Each strength contains replicate directories, with `data.rds`, `truth.rds`, and a directory per fitted method. Continuous GLS and GLSS share the `gls/` fit. The `replicates/` directory holds manifests and evaluations shared across the four strengths. Reports are collected under `reports/`.

Repeat the original fit command to resume. Existing split-root runs accept their original paths and options. Keep draw-backed runs at their original absolute paths so their saved draw manifests can resolve the chunks. Use separate results roots for smoke and full runs.

## Design and methods

The four strengths are **0.15, 0.20, 0.25 and 0.30**, each with **50 independent
replicates** by default. Data use the original pinned generator and reserve
five RNG streams per replicate, preserving existing count fingerprints.
The supplied graph treats all cross-series pairs equally.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study4-gls.R) | A rank-one dynamic Graph-Laplace fit learns affinity and global shrinkage over all 900 lag pairs. Continuous GLS and validation-selected GLSS share the fit. |
| [Competitors](tools/study4-competitors.R) | Poisson lasso, PNAR(1), PNAR(2), sa-PGSS and Graph WaveNet for forecasts; the native C++ penalized dynamic programming (PDP) solver for structural recovery and break location. |

GLSS uses a paired one-standard-error validation rule with circular blocks of
eight times. PNAR and Poisson lasso retain their existing predictors and tuning.
sa-PGSS tunes its own-series dynamics on validation. Graph WaveNet reuses
Study 1's [native R torch code](experiments/01-graph-error/neural-training.R),
12 observed lags, training-only standardization and validation MAE epoch selection.
It supplies point forecasts; no predictive coverage is added.

## Run Study 4

Use the [paper environment](README.md#linux-installation) and run from the
repository root. Install native R neural libraries and the pinned glmnet
version needed by PDP once:

~~~sh
Rscript GLS-paper/setup_environment.R --sign-reversal --neural
~~~

Run the following commands in the same terminal. Adjust each core budget to your allocation.

~~~sh
RESULTS="$PWD/results"

# 1. Generate shared data
Rscript GLS-paper/tools/study4-gls.R --action=data --results-dir="$RESULTS" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study4-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study4-competitors.R --action=plan --results-dir="$RESULTS" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study4-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study4-competitors.R --action=run --results-dir="$RESULTS" --cores=40

# 4. Build the joint report
Rscript GLS-paper/tools/study4-gls.R --action=report --results-dir="$RESULTS" --cores=1
~~~

Planning prints tasks, completion counts and the division of cores.
The data-only step is optional because run also prepares missing inputs.
First-time generation and PDP compilation fetch checksum-verified reference
sources. R plus a C++17 toolchain are required; use `--cxx=/path/to/g++` if
the PDP compiler is not on PATH.

A fresh full study has **200 condition panels, 400 GLS fits and 1,200 competitor
fits**, including 200 structural PDP fits. Continuous GLS and GLSS give two
forecast scores per GLS fit. The four GLS/GLSS forecasts and six competitors
give 2,000 panel–method scores. Each GLS fit uses **four chains, 15,000 iterations, 5,000 warm-up and
thin=1**, retaining **10,000 draws per chain and 40,000 per fit**. The 400 GLS fits therefore run 1,600 chains.

With the budgets above, GLS runs up to three panels with four chain workers
each. The competitor driver runs up to 40 panels with one worker each. Methods
within a panel run sequentially. sa-PGSS and PDP do not open nested worker pools.
BLAS, OpenMP and torch use one thread per compute worker. The parent processes
coordinate and may add small overhead. Budgets apply per command, so split the
cores between simultaneous groups. Use `--workers=2` to cap concurrent panels.

Select panels with `--replicate=1:5` and `--scenario=rho-015`. Replicate IDs
up to 100 remain available explicitly; the default is still 50. Competitors
accepts a list such as `--method=pnar-1,pnar-2`. For a workflow check use
`--profile=smoke --replicate=1 --scenario=rho-015` with fresh data/output roots.
Smoke keeps the scientific data dimensions and its original three GLS chains,
20 iterations, ten warm-up iterations and `thin=1`. It is not an inferential run.

Repeat a run command to reuse verified completed methods and chains. An
unfinished chain restarts from its fixed seed, preserving incomplete draw
files separately. New scientific or runtime settings require a fresh output
root; retain the same data root to reuse counts. Earlier three-chain,
5,000-iteration fits cannot be reused for the current formal run. Native R
neural results must be kept separate from historical Python-trained results.

## Read the results

After both groups finish, run the report step above. It verifies inputs, method
versions and artifact hashes, writes missing/failed jobs explicitly and stops
before averaging an incomplete study. Reporting needs all four strengths and
a contiguous selected replicate range.

Outputs are under `$RESULTS/study4-sign-reversal/reports/rep-001-050/` for the default selection:

| File | Contents |
| --- | --- |
| `jobs.csv`, `failures.csv` | Method completion and errors, including PDP. |
| `panel-scores.csv`, `distribution.csv` | Panel-level count MAE and deviance, means, SD, MCSE and quartiles. |
| `forecast-boxplots.pdf`, `forecast-boxplots-by-method.pdf` | Distributions across independent panels for all seven forecasters. |
| `structural-recovery.csv` | Recovery of both signs and inactive-edge exclusion for GLS and GLSS. |

Each replicate retains `paper-evaluation/forecasts.csv` and time-level
`by-time.csv`. Fit directories retain DSS paths, structural estimates,
chain support agreement, split Rhat and ESS. Independent replicates determine
MCSE; MCMC diagnostics measure within-fit sampling accuracy.

The [scientific guide and archived pilot](experiments/04-sign-reversal/README.md)
retain their original figures and scores. The pilot is one panel per strength
and does not estimate variation across repeated panels.

## Code layout

Use `tools/study4-gls.R` for shared data, GLS and the joint report, and
`tools/study4-competitors.R` for competitors. The standalone
`tools/study4-report.R` is a compatibility alias for the GLS report action.
`experiments/04-sign-reversal/driver-options.R`, `driver-schedule.R`,
`driver-data.R`, `driver-io.R`, `driver-gls.R`, `driver-competitors.R`
and `driver-report.R` separate planning, inputs, scheduling, fitting and summaries.
The original scientific generator, samplers, scoring and C++ solver remain separate.

## GLS family

On a fresh run, the standard GLS launcher fits both vanilla GLS and Pooled GLS on each frozen sign-reversal panel. An output root registered by the verified `provenance/published-gls/` reference reuses the published vanilla results for replicates 1–50. The launcher checks the count, truth and RNG files before scheduling only Pooled GLS fits on those panels. Explicit `--model=both` and `--model=vanilla` retain their usual behavior. Pooled GLS shrinks series intercepts toward a common level. The models use the same rank-one network, all 900 lag pairs, forecast windows, MCMC budget and DSS rule. Each posterior supplies its continuous forecast and validation-selected GLSS forecast. Verified completed vanilla posteriors can be reused with the current launcher.

~~~sh
Rscript GLS-paper/tools/study4-gls.R --action=run --results-dir=/Volumes/MCMC/GLS --cores=12
Rscript GLS-paper/tools/study4-gls.R --action=report --results-dir=/Volumes/MCMC/GLS --cores=1
~~~

For a registered archive, the standard report waits for the selected Pooled GLS fits. With all 50 replicates it writes `published-comparison-forecasts.csv` and `published-comparison-structure.csv` in the Pooled GLS report directory. These compare published and Pooled GLS means and between-panel standard deviations. Subset reports summarize the selected Pooled GLS panels.

The `gls-family/` report for runs with both raw fit records lists forecasts, recovery scores and comparisons of Pooled GLS with vanilla GLS by replicate. Forecast scores include MAE, RMSE, mean negative log predictive probability and the empirical coverage and width of exact 90% negative binomial mixture intervals. Fit draws and diagnostics use separate method directories. Use `--model=vanilla` or `--model=adaptive` for one baseline.
