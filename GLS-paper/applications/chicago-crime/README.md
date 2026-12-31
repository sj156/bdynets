# Chicago burglaries

The 2017 study forecasts monthly burglaries in 552 census block groups. To compare all four models, [use the common scoring rules](../four-models/CHICAGO-NB.md#compare-all-four-chicago-models).

| Step | Poisson and benchmarks | Negative binomial |
| --- | --- | --- |
| 1 | [Set up the study](../chicago-workstations/README.md#step-1-set-up-the-study) | [Set up the study](../four-models/CHICAGO-NB.md#step-1-set-up-the-study) |
| 2 | [Check the plan](../chicago-workstations/README.md#step-2-check-the-plan) | [Check the plan](../four-models/CHICAGO-NB.md#step-2-check-the-plan) |
| 3 | [Run and review the forecasts](../chicago-workstations/README.md#step-3-run-and-review-the-forecasts) | [Run and review the forecasts](../four-models/CHICAGO-NB.md#step-3-run-and-review-the-forecasts) |

## Earlier benchmarks for 2015

The 2015 study uses a different panel and evaluation year. Keep its results separate from the 2017 forecasts.

**Included data.** The [data directory](data/) includes 72 months of aggregated counts for 552 groups, adjacency matrices and a smaller 144-group panel. See [source and attribution](provenance/source.json).

The Chicago scripts use `adaptive` for **Pooled GLS**, the simplified working model. See the [GLS family code](gls/) and [shared results guide](../RESULTS.md).

For the three-method comparison, use the [552-group study](study/README.md) and [chicago-study.R](../../tools/chicago-study.R). It reports GLS, Pooled GLS and GLSS.

The instructions below reproduce the separate benchmark workflow. It compares two GLS fits with six PNAR specifications, sa-PGSS, Graph WaveNet and STGCN. Its joint report needs both sets of results. Keep these files separate from the [archived manuscript comparison](../../manuscript/README.md).

<a id="run-chicago"></a>

## Run the 2015 benchmarks

HTML reports require Pandoc. From the repository root, verify the PNAR data and prepare the software.

```sh
Rscript GLS-paper/applications/chicago-crime/scripts/verify_bundle.R
Rscript GLS-paper/setup_environment.R --neural
```

Run the two arms and build their report in the same terminal.

```sh
RESULTS="$PWD/results"

# Fit vanilla GLS and Pooled GLS
Rscript GLS-paper/tools/chicago-gls.R --action=run --results-dir="$RESULTS" --cores=10

# Fit all competitors
Rscript GLS-paper/tools/chicago-competitors.R --action=run --results-dir="$RESULTS" --cores=2

# Render the joint report and manuscript table
Rscript GLS-paper/tools/chicago-gls.R --action=report --results-dir="$RESULTS" --cores=1
```

Use `--action=plan` with either driver to print its plan. The checked-in panel already supplies the counts and graph. The GLS driver fits one specification at a time and uses up to ten cores for its ten chains. The PNAR driver assigns one model to each worker. With six cores all six models can fit at once. With fewer cores, each worker takes the next model as it finishes. `--cores=1` runs the models sequentially. Completed PNAR results can be reused with any core budget.

## Outputs and resume

`--results-dir` is the parent directory, as in Study 1. Open `$RESULTS/chicago-crime/reports/Chicago.html` for the report and `$RESULTS/chicago-crime/reports/tables/forecast-table.tex` for the manuscript table. The `gls/vanilla/` and `gls/adaptive/` directories hold GLS checkpoints and `competitors/` holds every competitor forecast and the combined 2015 scores. See [competitor setup](competitors/README.md) for R dependencies.

Repeat the original run command with the same results parent, package installation and sampler settings to resume. Runs started through `run.sh` can resume with their original shell command and output directory.

Each chain runs 12,000 iterations, discards the first 6,000 and retains every fifth posterior draw. Each specification retains 12,000 draws across chains and uses 2,000 for prediction. The seed is 20261212.

## Models and evaluation

| Specification | Baseline |
| --- | --- |
| Vanilla GLS | Each block has its own intercept, trend and seasonal coefficients with Gaussian priors. |
| Pooled GLS | Trend and seasonal coefficients vary by block under hierarchical normal priors. One common estimated slope multiplies the log of one plus each block’s mean count over the preceding 12 months. A regularized global–local prior shrinks block intercepts toward an estimated common intercept. |

Both specifications use self and adjacent-block log-count predictors at lags 1 and 2, one latent factor and the same zero-centered graph shrinkage prior. The graph gives 6,416 directed coefficient terms across the two lags.

The analysis uses 2010 for lag history, 2011–2013 for training, 2014 for validation and 2015 for evaluation. At each monthly forecast origin, the predictors use counts observed through the previous month. The GLS filter assimilates the new counts after forecasting. Earlier development used the 2015 outcomes, so this evaluation is exploratory.

The standard PNAR competitors use pooled or block-specific coefficients at orders 1 and 2. Two additional pooled variants include the same trailing-year predictor as Pooled GLS. The report compares both GLS specifications with the validation-selected PNAR model from each family and includes individual candidate scores. The PNAR output records numerical instability when fitting sparse blocks.

See the [archived counts and graph](data/) and [data provenance](provenance/).

[Replication inputs and provider terms](../../../data/RIGHTS.md)
