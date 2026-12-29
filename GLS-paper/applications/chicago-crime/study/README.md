# Monthly Chicago burglaries

The archived label `adaptive` identifies **Pooled GLS**, the simplified working model.

The [Chicago driver](../../../tools/chicago-study.R) compares one-month-ahead forecasts on 552 census block groups. It fits GLS and Pooled GLS. Each fit uses the training draws to screen links. The forecasts use all eligible lags and update the state through 2014. The three [input CSVs](../data/) ship with the checkout.

## Setup

Run from the repository root, which contains `GLS-paper/` and `bdynets/`. Complete the [shared setup](../../../README.md#install-from-github) once per machine. It uses R 4.1 or later and C/C++17 build tools. HTML reports also need Pandoc.

```sh
Rscript --vanilla GLS-paper/setup_environment.R
```

Skip this step if the current checkout already has a verified build. For an isolated installation, pass the same absolute `--library=...` to setup and each driver command.

## Local test and formal batch

```sh
bash GLS-paper/tools/chicago-batch.sh short "$PWD/results/check-chicago" 4
```

The short test uses four chains of 400 iterations. Check
`chicago-crime/short/reports/Chicago.html` under the results directory.
Use the following command on the fitting machine for the formal schedule.

```sh
bash GLS-paper/tools/chicago-batch.sh full "$PWD/results/chicago-nb-amplitude" 10
```

The batch verifies the package build and inputs before fitting and
reporting. Set `CHICAGO_LIBRARY` to use a separate R library.

## Run the pilot

Both GLS models fit a negative binomial likelihood with a sampled global size. The default screen reports terms whose posterior probability of exceeding 0.01 in RMS magnitude exceeds 0.5. Set `GLS_SELECTION=dss` to request the optional GLSS analysis. With thinning by five, each pilot chain saves 2,000 draws after warmup.

```sh
RESULTS="$PWD/results"
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=data --profile=pilot --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=plan --profile=pilot --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=run --profile=pilot --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=report --profile=pilot --results-dir="$RESULTS" --cores=1
```

Open `$RESULTS/chicago-crime/pilot/reports/Chicago.html`. The plan is read-only. Data preparation checks SHA-256 fingerprints, graph alignment, lag transformations and the timing of predictors under perturbed outcomes. Run and report repeat those inexpensive checks. The pilot and smoke profiles check execution and sensitivity. Their short chains cannot establish convergence.

## Run the full study

```sh
RESULTS="$PWD/results"
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=plan --profile=full --results-dir="$RESULTS" --cores=10
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=run --profile=full --results-dir="$RESULTS" --cores=10
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=report --profile=full --results-dir="$RESULTS" --cores=1
```

Open `$RESULTS/chicago-crime/full/reports/Chicago.html`. Use `--profile=full` or its alias `--profile=publication`. Each profile has a separate subdirectory under `$RESULTS/chicago-crime/`.

## Profiles and restart

| Profile | Chains per fit | Sweeps | Warmup | Thin | Prediction draws | Path draws | Validation draws | Penalties |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| smoke | 2 | 20 | 10 | 1 | 8 | 8 | 8 | 4 |
| short | 4 | 400 | 200 | 1 | 80 | 120 | 80 | 24 |
| pilot, default | 4 | 15,000 | 5,000 | 5 | 80 | 120 | 80 | 24 |
| full | 10 | 12,000 | 6,000 | 5 | 2,000 | 1,000 | 1,000 | 100 |

Use `--model=vanilla` to fit GLS, or `--model=adaptive` for Pooled GLS alone. Omit `--model` to run both parents or build the joint report. The default order is GLS followed by Pooled GLS. The last three columns apply only to DSS.

Repeat the same run command to resume. Keep the checkout, package build, worker settings and absolute results path fixed for unfinished fits. Completed validation candidates can be reused. The worker budget limits concurrent chains. The sampler falls back to serial execution when it cannot detect physical cores. On Windows the Pooled GLS fit runs serially to preserve the custom calendar update.

Checkpoints are saved every 500 sweeps. Smoke and pilot runs can reuse completed chains. An interrupted short chain starts again from its beginning.

### Report on another machine

The two compact results include the data, code and settings fingerprints and checksums of the saved records. To render on a matching checkout elsewhere, copy the two `gls/vanilla/compact/` and `gls/adaptive/compact/` directories under the same profile and run the report command. Keep draw archives where they were created.

## Analysis

- Use 2010 for histories, 2011–2013 to estimate parameters, 2014 for validation and 2015 for evaluation. Forecast each month before assimilating its counts into the state. Earlier development examined 2015, so this comparison is exploratory.
- Model 552 census block groups. Each of the 1,328 undirected boundaries permits both directions at both lags. Include own lags 1 and 2. Standardize each lagged log count using training data only and hold training-constant predictors at zero. The same graph prior and dynamic factor structure apply to both parent fits.
- GLS gives each group its own intercept, trend, annual sine and cosine coefficients. Pooled GLS partially pools the intercept and the three calendar slopes and adds a shared slope for the log of one plus the preceding 12-month local mean. Keep the custom time-index lookup in `../gls/baseline.R`. The two existing parent scripts `../gls/model.R` and `../gls/forecast.R` handle estimation and rolling forecasting. This driver uses its own projection, analysis and report.
- Optional GLSS keeps all 1,104 own lag terms. It selects neighbors by the paired one-standard-error rule on monthly 2014 negative log predictive probabilities, using three-month circular blocks. The validation sweep uses nonnegative intensity-weighted DSS multipliers and explicit own-only and continuous endpoints. Full retention yields exactly the GLS forecast. A second balanced draw subset and validation seed check stability. Only the primary weights determine the 2015 forecasts.
- Compare 6,624 group-months in 2015. Report RMSE, MAE, NLPD, central 95% predictive coverage and width, group mean and within-group error, and monthly totals. Paired summaries leave out one month at a time and resample four circular three-month blocks 10,000 times. These ranges are descriptive.
- At the pre-assimilation state, compare group 365's expected rate when the previous counts of 364 and 541 are exchanged. Also compare source-specific slopes with their mean on the original log-count scale across the panel. This is a sensitivity calculation holding the state fixed. It cannot establish a causal effect or superiority to a separately fitted aggregate model.
- Check `diagnostics.csv`, `discount.csv`, `chains.csv` and `focal_chain.csv` for mixing, discount transitions and sensitivity to individual chains. Review flags include split R-hat above 1.01, bulk or tail ESS below 400, or missing diagnostics. The projection inherits its parent's chains.

All tables are in `reports/`. The main files are `scores.csv`, `paired.csv`, `monthly.csv`, `cells.csv`, `screen.csv` (or `dss.csv`, `stability.csv` and `terms.csv` with DSS), `focal.csv`, `identity.csv` and `influence.csv`. The analysis retains both validation paths, draws used for selection, and all cell-level forecasts. For a separate short restart and timing test with the checkout installed in the active R library, run `Rscript --vanilla GLS-paper/applications/chicago-crime/study/check.R` from the repository root.
