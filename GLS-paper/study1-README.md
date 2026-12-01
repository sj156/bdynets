# Study 1 — Graph error

Can GLS identify the sites that predict each target one time step later when the supplied network omits some true neighbors? Study 1 fixes the correct lag at one. Its primary outcome is recovery of directed incoming neighbors. Pooled PNAR(1) is the reference for the secondary forecast comparison.

## Design and methods

The full generator draws a directed graph on 20 sites with five random block labels. It accepts graphs whose true incoming degrees vary across sites. All sites use the same lag-1 PNAR coefficients. The log mean has intercept 0.20, an own lag-1 log-count coefficient of 0.20, and a coefficient of 0.30 on the average of the neighbors’ lag-1 log counts, where the log count is log(1 + count). For a target with `d` incoming neighbors, each neighbor contributes `0.30/d`. Targets with no neighbors use only their own lag.

Degree-preserving swaps then corrupt the map supplied to the forecasters. Training uses 100 or 200 observations, followed by 100 for validation and 200 for testing. At each training length, the target fractions of displaced edges are 0%, 25% and 50%. The discrete swaps can give a different realized fraction.

The optional `T100-error25-strong` sensitivity doubles the total neighbor coefficient to 0.60 with 100 training observations and 25% target displacement. Each parent contributes `0.60/d` to a target with `d > 0` parents. The intercept and own-lag coefficient are both 0.20. The matched baseline and stronger panels start from the same initial counts and use the same true graph, supplied map and matched copula waiting times within each time bin. Extra arrivals at the stronger rate use a separate random stream. Each panel uses its own coefficient throughout the 100-step burn-in and subsequent observations, so the realized prehistories and counts can differ. The comparison measures sensitivity of neighbor recovery to signal strength.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study1-gls.R) | `gls` admits all ordered pairs with distance-based shrinkage, `gls-restricted` admits only self and supplied neighbors, and `gls-flat` uses constant affinity. Each admissible pair has its own lag-1 effect and local shrinkage scale. Full GLS considers 400 ordered pairs, including 20 own lags. The flat fit is shared across supplied maps on the same count panel. |
| [Competitors](tools/study1-competitors.R) | `pooled-pnar`, `pnar1`, `pnar2`, `poisson-lasso`, `sa-pgss`, `stgcn` and `graph-wavenet`. |

Pooled PNAR(1) is the primary forecasting benchmark and uses the supplied neighbor average and own count at lag 1. Target-specific PNAR fits those coefficients separately for each series, using one or two lags of the supplied map. PNAR(2) is an auxiliary forecast comparator. The all-pairs Poisson lasso screens individual sources at lag 1, including sources outside the map. The edgewise sa-PGSS filter uses each series' own history. For each training length and replicate, the lasso and sa-PGSS use the same counts and method-specific seed across map-error levels.

The two neural models are implemented in [R torch](experiments/01-graph-error/neural-models.R). STGCN uses the symmetrized supplied map. Graph WaveNet combines forward and reverse supports from that map with a learned adjacency. Both use the preceding 12 count observations for one-step point forecasts. Counts are standardized using the training period. Each model fits on training data and selects the epoch by validation mean absolute error on the count scale. The lasso penalty and sa-PGSS settings are also selected on validation. Every method forecasts the same 200 test times in the full profile.

The native architectures follow the repository's pinned STGCN and Graph WaveNet references. Their source revisions and licenses are listed in the [directed-grid benchmark guide](experiments/directed-grid/benchmarks/README.md). With parameters held fixed, the [R regression test](experiments/tests/study1-neural-models.R) compares predictions and input gradients with those references on an asymmetric graph with an isolated site. Independent training runs can select different weights across implementations.

The six default conditions × 50 replicate IDs give **300 condition–replicate combinations** and 3,000 scheduled method jobs (2,100 external and 900 GLS). Graph-error conditions at the same training length share counts and splits within replicate. The manuscript's longer published reference case and four intermediate-error conditions are planned extensions.

The paper uses ten discount values, 0.90, 0.91, …, 0.99, and assigns prior probability 0.10 to each. This is the default for all three Study 1 GLS fits. At each MCMC iteration the collapsed update samples the discount from its conditional posterior on the chosen grid, integrating out the factor path given the augmented observations and current coefficients. It then draws the factor path conditional on that discount. A second update proposes each selected edge’s local scale and coefficients jointly and uses the count likelihood and factor-path density to accept or reject the proposals. A further update rescales the global shrinkage scale, persistent coefficients and dynamic loadings together. It draws a candidate scale with a slice sampler using the training count likelihood, then corrects for the factor-path density. A complementary update integrates out the lag coefficients under the Pólya–Gamma augmentation when proposing the global scale, reconstructs the coefficients at that scale, and applies the factor-path correction.

The primary neighbor-recovery rule screens directed cross-site pairs using the training posterior. For each pair, compute the root mean square (RMS) of its total coefficient over training times, including its persistent and dynamic components, on the standardized lag-predictor scale. Select the source if the posterior probability that this RMS exceeds 0.01 is greater than 0.5. Each fit estimates the probability with up to 600 chain-balanced posterior draws, using the same draws across pairs. Exclude own lags when scoring recovery.

DSS gives a sparse forecast for the secondary predictive comparison. Each candidate keeps the fitted own-lag effect and penalizes cross-site multipliers. DSS selects the fewest cross-site links within one paired standard error of the best validation deviance. Its forecast can therefore use own history alone. The validation table records the cross-site count in `n_selected_neighbors`. Continuous GLS forecasts use every fitted coefficient.

Replicates 1 and 2 at `T100-error25` and their matched stronger-signal panels informed the choice of the primary recovery summary. Use independent replicate IDs or a separate seed stream for the confirmatory experiment and report the development panels separately.

All three full-profile GLS fits run four chains of 17,000 iterations each. The first 2,000 iterations of each chain are warmup. With `thin = 1`, the sampler retains every subsequent draw, giving 15,000 draws per chain and 60,000 per fit. Before interpreting a fit, inspect the chains’ discount frequencies, global shrinkage scale and coefficient diagnostics. The smoke profile is an execution check.

## Run the study

From the repository root, run `Rscript GLS-paper/setup_environment.R` to install the package in the [paper environment](README.md#linux-installation). All seven competitors run in R. For STGCN and Graph WaveNet, install the R package `torch` and its native libraries once on each fitting machine:

```sh
Rscript --vanilla -e 'if (!requireNamespace("torch", quietly = TRUE)) install.packages("torch", repos = "https://cloud.r-project.org"); if (!torch::torch_is_installed()) torch::install_torch()'
```

Each arm defaults to a plan. For the confirmatory example, use fresh base seed 200426 and a new results directory. The two development panels used base seed 200425. Supply the same seed during data generation and to both fitting arms, including any matched stronger-signal runs. Existing fixed-lag panels and non-neural fits are compatible. If a results directory already contains Python neural fits, use a new `--output` with the same `--data-root` to fit the R versions. Their software identities are recorded separately.

```sh
TOOLS=GLS-paper/tools
RESULTS="$PWD/GLS-paper/results/study1-confirmatory-200426"
SEED=200426
PANELS="$RESULTS/panels"
Rscript "$TOOLS/study1-gls.R" --action=plan --profile=full --seed="$SEED" --data-root="$PANELS" --output="$RESULTS"
Rscript "$TOOLS/study1-competitors.R" --action=plan --profile=full --seed="$SEED" --data-root="$PANELS" --output="$RESULTS"

Rscript "$TOOLS/study1-gls.R" --action=data --profile=full --seed="$SEED" --output="$PANELS"
Rscript "$TOOLS/study1-gls.R" --action=run --profile=full --seed="$SEED" --data-root="$PANELS" --output="$RESULTS" --discount-range=0.90,0.99 --cores=12
Rscript "$TOOLS/study1-competitors.R" --action=run --profile=full --seed="$SEED" --data-root="$PANELS" --output="$RESULTS" --cores=40
Rscript "$TOOLS/study1-gls.R" --action=report --profile=full --seed="$SEED" --data-root="$PANELS" --output="$RESULTS"
```

Use `--discount-range=0.85,0.98` to fit ten equally spaced discount values including both endpoints. To choose the points yourself, use `--discount-grid=0.85,0.90,0.97`. Each point has equal prior probability. Values must be strictly between zero and one. The GLS driver prints the grid with `--action=plan`. Generate panels and fit models with the same package installation. For a sensitivity run, point `--data-root` at those same panels and choose a separate `--output` directory. To resume a fit, use its original grid and output directory.

Both fitting arms can run on machines that can read the generated data and write to the same result store. The full profile uses IDs 1–50. For a one-ID execution check, use `--profile=smoke` throughout, set `RESULTS="$PWD/GLS-paper/results/smoke/study1-fixed-lag"` and `PANELS="$RESULTS/panels"`. To inspect one baseline condition, add `--scenario=T100-error25` to data generation and both fits. To run the separate stronger-signal sensitivity, pass `--scenario=T100-error25-strong` to generation and both fits with the same base seed and replicate IDs. The report action takes the data root and result directory and collects all completed baseline and sensitivity panels there.

If pooled PNAR(1) has already finished on the new fixed-lag panels, the remaining six competitors can be run on those same panels. Set `SEED` to the base seed that generated those panels. Use the original `--output` and, for a separate panel directory, the original `--data-root`.

```sh
Rscript "$TOOLS/study1-competitors.R" --action=run --profile=full --seed="$SEED" --data-root="$PANELS" --output="$RESULTS" --method=pnar1,pnar2,poisson-lasso,sa-pgss,stgcn,graph-wavenet
```

Both drivers print the job plan before fitting. It lists the conditions, replicate IDs, methods, counts of new and saved fits, and the allocation of workers across datasets. Use `--action=plan` with the same options to preview the schedule.

The driver detects the cores available to the current process, accounting for physical cores, job allocations and container limits. Omitting `--cores` uses the smaller of that count and four. Supplying `--cores=N` uses the smaller of that count and N. On a 12-core machine the GLS command above fits up to three datasets at once, with one worker per chain and four chains per fit. It runs the selected GLS methods in sequence within each dataset. The competitor arm also runs selected methods in sequence within each dataset, with one worker per dataset.

On a 40-core machine, the competitor command above starts up to 40 single-threaded competitor workers for the 300 datasets. Each worker takes another dataset when it finishes. The same core budget supports ten concurrent four-chain GLS fits.

To resume an interrupted fit, repeat the same run command with the original output directory and sampler settings. The GLS driver resumes committed MCMC checkpoints by default. A completed method job is reused after its input and fit identities are checked. Use the same installed R and package environment on workers that share the result store.

## Read the results

Open `$RESULTS/reports/01-graph-error.html` for the joint report. The [R Markdown source](reports/01-graph-error.Rmd) covers the expanded comparison. The [archived one-replicate HTML](reports/01-graph-error.html) used the earlier one-lag truth and pooled PNAR as its sole external benchmark. The panel manifest under `$PANELS/01-graph-error/panels.csv` identifies each panel by condition, replicate, seed and checksum. The following exports are under `$RESULTS/01-graph-error/`.

Read the primary recovery tables for the marginal screen alongside the supplied map and the Poisson lasso. Start with cross-site recall and precision, then compare recovery within each true incoming degree. The report gives mean target recall and the mean number of falsely selected incoming sources per target. Sites with zero incoming degree contribute to false selections and have undefined recall. The site scores are averaged within each panel and degree, then across independent replicates. The supplied map itself has precision and recall equal to one minus achieved displacement because the map preserves every site's degree.

The removed-link recall and inserted-link selection rate show what happens to the specific directions affected by map error. Own lags are excluded throughout neighbor recovery. The secondary forecasting tables show paired test deviance relative to pooled PNAR(1) and the change in full-minus-restricted GLS deviance from 0% to 50% target error. Archived reports identify their design separately. Use a new results directory to generate the fixed-lag panels.

Check `jobs.csv` and `failures.csv` for incomplete fits. In `paired.csv`, read `paired_n`, `finite_n` and `nonfinite_n` with each difference and its Monte Carlo standard error. Retain split R-hat and effective-sample-size flags from the dynamic GLS fits' `diagnostics.csv` files when presenting comparisons. The default monitoring thresholds are split R-hat ≤ 1.01 and ESS ≥ 400. These diagnostics describe within-fit sampling accuracy. The paired standard error describes variability across independent replicates.
