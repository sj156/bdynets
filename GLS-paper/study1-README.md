# Study 1 — Forecasting and neighbor recovery under graph error

In this workflow `--model=adaptive` selects **Pooled GLS**, the simplified working model.

- **Design.** Each of 50 replicates generates 50 periods at 20 sites. Ten downstream sites each draw two distinct upstream parents with coefficients +0.75 and −0.75. Every site has own-lag coefficient 0.20 on log-counts centered at log(81), with reference rate 80. The correct map and the map with 25% target edge displacement share the same counts. Periods 1–24 fit the models, 25–30 select tuning settings, and 31–50 evaluate rolling one-step forecasts.
- **Models.** The GLS launcher fits vanilla GLS with independent intercepts and Pooled GLS with partially pooled intercepts. Each posterior produces continuous GLS and its validation-selected sparse projection, GLSS. The graph-error panels have no calendar covariates. The seven competitors are pooled PNAR(1), target-specific PNAR(1) and PNAR(2), Poisson lasso, sa-PGSS, STGCN, and Graph WaveNet. The full schedule has 200 GLS fits (100 per prior) and 700 competitor jobs.
- **Neighbor recovery.** Compare directed precision and recall, recovery of removed links, and selection of inserted links. Own lags are excluded. GLS screens cross-site effects using their training-posterior RMS amplitude.
- **Forecasts.** Compare count MAE, count RMSE, mean negative log predictive probability, and 95% predictive interval coverage and width against pooled PNAR(1) on matched replicates.

## Does knowing the map improve GLS?

Keep the original 50 count panels, their 24/6/20 splits and all 400 candidate lag pairs. Fit NB GLS separately under the correct, displaced and neutral maps, giving **three fits per panel**. The neutral fit assigns every cross-link the geometric mean of the original 380 cross-link prior weights. The 20 self-lag weights are unchanged. The product of all 400 weights remains one. The same neutral fit therefore serves both maps. The supplied directed distances determine fixed prior weights in this study.

The two main outcomes are cross-link screen F1 and rolling one-step MAE. Compare correct minus neutral and displaced minus neutral within each panel. Displaced minus correct measures sensitivity to the five swaps. Use the displaced map to identify the five omitted and five inserted links when scoring both the neutral fit and the displaced fit. Use paired standard errors across panels. An empty screen contributes zero F1 and undefined precision. The sparse DSS projections and competitor models are outside this contrast.

From the repository root, use a dedicated installation of this checkout of bdynets with ps, filelock and digest. The commands below use a new results parent. The optional check replays the first historical Poisson correct-map fit and compares its 28 archived scores. The NB report uses only complete triplets of fresh fits.

```sh
RESULTS="$PWD/map-results"
Rscript --vanilla GLS-paper/tools/study1-map.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript --vanilla GLS-paper/tools/study1-map.R --action=check --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/study1-map.R --action=run --results-dir="$RESULTS" --cores=12 --replicate=1:50
Rscript --vanilla GLS-paper/tools/study1-map.R --action=report --results-dir="$RESULTS" --cores=1
```

The map comparison regenerates panels when needed. Use `--replicate=1:5` to run or report a subset. Each fit uses four chains, 17,000 sweeps per chain, 2,000 warmup and no thinning. The driver uses the independent-intercept model and pre-hybrid sampler settings of the archived comparison. It screens on 600 chain-balanced draws with RMS threshold 0.01 and posterior probability above one half. Rolling predictions also use 600 draws. The regenerated panels must reproduce the six saved pooled-PNAR metrics for both maps before fitting. The benchmark archive is pinned by SHA-256. A paired reconstruction check cannot certify all historical MCMC draws.

Repeat the run command to resume verified checkpoints at 500-sweep intervals. The driver checks for 16 GiB free before starting each job. It retains compact results, diagnostics and summary traces after verifying the saved record and retiring corresponding draw chunks. Use a fresh root if the binary, fitting script or settings change. Reports under `study1-map/reports` include `map-comparison.tex` for a document with booktabs, paired contrasts, panel scores and diagnostic flags. Flags never exclude panels. Partial reports show the matched denominator.

## Output layout

`--results-dir` takes the parent of the four study directories. For example, `--results-dir="$PWD/results"` writes `results/study1-graph-error/rep-001/data.rds`. Each replicate stores its shared generated data once. Each map folder contains `map.rds` and the corresponding method folders. The optional strong-signal condition has its own counts and its own `data.rds`. Reports are collected under `reports/`.

The unchanged GLS plan, run and report commands cover both priors. Use `--model=vanilla` or `--model=adaptive` to request one prior. Pooled GLS checkpoints, draws and DSS scores go under `$RESULTS/adaptive/study1-graph-error`. The joint HTML includes scores and paired differences for GLS and GLSS. Its detailed family tables are in the Pooled GLS study's `reports/` folder.

For the original `study1/panels/01-graph-error` archive, passing its parent (e.g. `--results-dir=/Volumes/MCMC/GLS`) automatically uses the saved panel files. The family run verifies completed vanilla records against the panel checksums, MCMC schedule and requested discount grid before skipping them. Pooled GLS draws then go in `study1/adaptive/01-graph-error`. For a partial archive made with an older runtime, missing vanilla fits go in `study1/vanilla-current/01-graph-error`. Reports distinguish reference runtimes. The historical jobs predate the current hybrid sampler.

Repeat the original fit command to resume. Existing split-root runs accept their original paths and options. Keep draw-backed runs at their original absolute paths so their saved draw manifests can resolve the chunks. Use separate results roots for smoke and full runs.

## Run Study 1

Follow the [paper environment setup](README.md#install-from-github), then run the commands below from the repository root in the same terminal. The [Study 1 settings](experiments/01-graph-error/defaults.R) supply the full profile and confirmatory seed (200426). Each command specifies the task, results root, and core budget.

```sh
RESULTS="$PWD/results"

# 1. Generate shared data
Rscript GLS-paper/tools/study1-gls.R --action=data --results-dir="$RESULTS" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study1-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study1-competitors.R --action=plan --results-dir="$RESULTS" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study1-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study1-competitors.R --action=run --results-dir="$RESULTS" --cores=40

# 4. Render the joint HTML report
Rscript GLS-paper/tools/study1-gls.R --action=report --results-dir="$RESULTS" --cores=1
```

- Planning generates missing panels. Running prints the current plan before fitting.
- For an EDA preview, run the report command immediately after generating panels.
- Adjust the core budgets to your allocation. Data generation and reporting use one process.

## Outputs and run options

- **Report.** Open `results/study1-graph-error/reports/01-graph-error.html`. It shows count trajectories, zero frequencies, and map changes after generation. Completed fits add mixing diagnostics, neighbor recovery, and paired forecast comparisons. [Report source](reports/01-graph-error.Rmd)
- **Diagnostics.** Full GLS uses four chains of 17,000 iterations, including 2,000 warmup per chain. Inspect split R-hat and ESS alongside each chain’s discount frequencies. The monitoring thresholds are 1.01 and 400, respectively.
- **Progress and resume.** After rendering, inspect `jobs.csv` and `failures.csv` under `results/study1-graph-error/reports/`. Repeat the same fit command to resume with the original panels, seed, and sampler settings.
- **Smoke run.** Choose a separate results directory and use `--profile=smoke` throughout.
- **Optional sensitivity.** Add `--scenario=T50-error25-strong` to data generation and fitting to double the neighbor coefficient magnitude from 0.75 to 1.50. Use the same seed and replicate IDs. Omit the scenario flag when rendering.
