# Study 1 — Graph error

How much does GLS gain by admitting sources outside an inaccurate network map? For each underlying count panel we change only the graph supplied to the forecaster, so errors in the graph can be distinguished from changes in the observations.

## Design and methods

The full generator uses 20 count series. It draws a directed five-block graph, generates counts from a Poisson network autoregression (PNAR), and replaces true edges by degree-preserving swaps. Training uses 100 or 200 observations, followed by 100 for validation and 200 for testing. At each training length, the target fractions of displaced edges are 0%, 25% and 50%. The discrete swaps can give a different realized fraction.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study1-gls.R) | `gls` admits all ordered pairs with distance-based shrinkage, `gls-restricted` admits only self and supplied neighbors, and `gls-flat` uses constant affinity. The flat fit can be reused across supplied maps for the same underlying panel. |
| [Competitors](tools/study1-competitors.R) | `pooled-pnar`, `pnar1`, `pnar2`, `poisson-lasso`, `sa-pgss`, `stgcn` and `graph-wavenet`. |

Pooled PNAR is the reference because the generator shares its own-lag and neighbor-average coefficients across targets. Target-specific PNAR fits those coefficients separately for each series, using one or two lags of the supplied map. The all-pairs lasso can select links outside the map. The edgewise sa-PGSS filter uses each series' own history. These two graph-independent methods use the same counts and method seed across map-error levels at a given training length and replicate.

STGCN uses the symmetrized supplied map. Graph WaveNet combines forward and reverse supports from that map with a learned adjacency. Both use the preceding 12 count observations for one-step point forecasts. The lasso penalty, sa-PGSS settings and neural training epochs are selected on validation. Every method forecasts the same 200 test times in the full profile.

Six conditions × 50 replicate IDs give **300 condition–replicate combinations** and 3,000 scheduled method jobs (2,100 external and 900 GLS). Graph-error conditions at the same training length share counts and splits within replicate. The manuscript's longer published reference case and four intermediate-error conditions are planned extensions.

All three GLS fits put equal prior mass on the ten discounts 0.90, 0.91, …, 0.99. At each MCMC iteration the collapsed update samples the discount after integrating out the factor path conditional on the augmented observations and the current coefficients. It then draws the factor path conditional on that discount. A second update proposes each selected edge’s local scale and coefficients jointly and uses the count likelihood and factor-path density to accept or reject the proposals. Both updates use the training counts.

The full profile runs four chains per fit and discards the first 4,000 sweeps of each chain. The graph-informed models run 64,000 sweeps per chain and the flat-affinity model runs 104,000. Storing every tenth post-warmup draw yields 6,000 and 10,000 draws per chain, respectively. The smoke profile is an execution check. Before interpreting a fit, inspect the chains’ discount frequencies, global shrinkage scale and coefficient diagnostics.

## Run the study

Install the [paper environment](README.md#linux-installation) with the revised `bdynets` package and run from the repository root. Set `BDYNETS_PYTHON` to a Python interpreter with NumPy, pandas and PyTorch for the two neural methods. Study 1 uses the [directed-grid benchmark implementations](experiments/directed-grid/benchmarks/README.md) shipped in this repository. Each arm defaults to a plan. For a fresh run, choose an empty results directory and generate the panels there once for both fitting arms.

```sh
TOOLS=GLS-paper/tools
RESULTS="$PWD/GLS-paper/results/discount-10-collapsed"
PANELS="$RESULTS/panels"
Rscript "$TOOLS/study1-gls.R" --action=plan --profile=full
Rscript "$TOOLS/study1-competitors.R" --action=plan --profile=full

Rscript "$TOOLS/study1-gls.R" --action=data --profile=full --output="$PANELS"
Rscript "$TOOLS/study1-gls.R" --action=run --profile=full --data-root="$PANELS" --output="$RESULTS" --cores=12
Rscript "$TOOLS/study1-competitors.R" --action=run --profile=full --data-root="$PANELS" --output="$RESULTS" --cores=40
Rscript "$TOOLS/study1-gls.R" --action=report --profile=full --data-root="$PANELS" --output="$RESULTS"
```

Both fitting arms can run on machines that can read the generated data and write to the same result store. The full profile uses IDs 1–50. For a one-ID execution check, use `--profile=smoke` throughout, set `RESULTS="$PWD/GLS-paper/results/smoke/discount-10-collapsed"` and `PANELS="$RESULTS/panels"`. To inspect one condition, add `--scenario=T100-error25` to data generation and both fits. The report action collects the entire saved study.

If pooled PNAR is already complete, add only the six new competitors to the same panels and result store. Use the original `--output` and, for a separate panel directory, the original `--data-root`.

```sh
Rscript "$TOOLS/study1-competitors.R" --action=run --profile=full --data-root="$PANELS" --output="$RESULTS" --method=pnar1,pnar2,poisson-lasso,sa-pgss,stgcn,graph-wavenet
```

Both drivers print the job plan before fitting. It lists the conditions, replicate IDs, methods, counts of new and saved fits, and the allocation of workers across datasets. Use `--action=plan` with the same options to preview the schedule.

The driver detects the cores available to the current process, accounting for physical cores, job allocations and container limits. Omitting `--cores` uses the smaller of that count and four. Supplying `--cores=N` uses the smaller of that count and N. On a 12-core machine the GLS command above fits up to three datasets at once, with one worker per chain and four chains per fit. It runs the selected GLS methods in sequence within each dataset. The competitor arm also runs selected methods in sequence within each dataset, with one worker per dataset.

On a 40-core machine, the competitor command above starts up to 40 single-threaded competitor workers for the 300 datasets. Each worker takes another dataset when it finishes. The same core budget supports ten concurrent four-chain GLS fits.

To resume an interrupted fit, repeat the same run command with the original output directory and sampler settings. The GLS driver resumes committed MCMC checkpoints by default. A completed method job is reused after its input and fit identities are checked. Use the same installed R and package environment on workers that share the result store.

## Read the results

Open `$RESULTS/reports/01-graph-error.html` for the joint report. The [R Markdown source](reports/01-graph-error.Rmd) covers the expanded comparison. The [archived one-replicate HTML](reports/01-graph-error.html) used pooled PNAR as its sole external benchmark. The panel manifest under `$PANELS/01-graph-error/panels.csv` identifies each panel by condition, replicate, seed and checksum. The following exports are under `$RESULTS/01-graph-error/`.

Start with test count deviance and the realized displacement recorded in `jobs.csv`. The joint report shows each method minus pooled PNAR. For the primary contrast, the report subtracts restricted-GLS deviance from all-pairs GLS deviance within each replicate, then compares that difference at 50% and 0% target error. It gives the number of matched replicates and the Monte Carlo standard error separately for each training length. The underlying scores are in `comparison.csv`. A negative change favors admitting sources outside the supplied graph as the map deteriorates.

The report also plots the panel-level deviance differences against achieved displacement and summarizes `pairs-removed` recall and `pairs-inserted` selection rates. Each rate includes its number of contributing replicates. At 0% graph error both edge sets are empty and both rates are undefined.

Check `jobs.csv` and `failures.csv` for incomplete fits. In `paired.csv`, read `paired_n`, `finite_n` and `nonfinite_n` with each difference and its Monte Carlo standard error. Retain split R-hat and effective-sample-size flags from the dynamic GLS fits' `diagnostics.csv` files when presenting comparisons. The default monitoring thresholds are split R-hat ≤ 1.01 and ESS ≥ 400. These diagnostics describe within-fit sampling accuracy. The paired standard error describes variability across independent replicates.
