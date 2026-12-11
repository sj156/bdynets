# Chicago burglary forecasts on 552 blocks

The workstation launcher fits **vanilla GLS and adaptive GLS**, with ten MCMC chains per specification. It then fits six PNAR competitors and produces the forecast table for the manuscript.

## Run both specifications

Use Bash on Linux or macOS with R 4.1 or later, the R build tools for C++17, and Pandoc available to R. Start in the root of the `bdynets` checkout containing this launcher. For a first checkout, run `git clone https://github.com/sj156/bdynets.git` followed by `cd bdynets`.

Paste the whole block into the same terminal.

```bash
launcher=GLS-paper/applications/chicago-crime/formal/run.sh
results="$HOME/bdynets-results/chicago/manuscript-10chains"

bash "$launcher" --action=setup &&
  bash "$launcher" --action=plan --out="$results" &&
  bash "$launcher" --out="$results"
```

Setup installs the bundled R source package into the Chicago launcher's `.Rlibrary/` and checks the report dependencies. A first installation may download missing R packages from CRAN. The source archive pins the two-lag hybrid sampler used in the pilot. The plan prints the model names, chain count and output directory. The last command runs the analysis in the foreground.

The launcher fits vanilla GLS first and adaptive GLS second. Each fit uses up to ten workers for ten independently seeded chains. Each chain runs 12,000 iterations with 6,000 warmup iterations and saves every fifth posterior draw. Each specification therefore retains 12,000 draws across chains and uses 2,000 for prediction. The seed is 20261212.

## Resume or rebuild the report

To resume after an interruption, run this command from the repository root with the same package installation and output directory.

```bash
bash GLS-paper/applications/chicago-crime/formal/run.sh \
  --out="$HOME/bdynets-results/chicago/manuscript-10chains"
```

The launcher resumes saved chains and reuses completed forecasts after verifying their inputs. For a new sampler configuration, choose a new output directory. To regenerate the tables and HTML from completed forecasts, add `--action=report` to the command above. The `models` and `competitors` actions also run individually.

The finished report is `$HOME/bdynets-results/chicago/manuscript-10chains/Chicago.html`. The manuscript table is `tables/forecast-table.tex` in the same results directory. The `tables/` folder also contains scores, paired monthly comparisons, coverage and MCMC diagnostics. Chain checkpoints are under `fits/` and PNAR predictions and validation selections are under `pnar/`.

## Models and evaluation

| Specification | Baseline |
| --- | --- |
| Vanilla GLS | Each block has its own intercept, trend and seasonal coefficients with Gaussian priors. |
| Adaptive GLS | The trend and seasonal coefficients are shared. One common estimated slope multiplies the log of one plus each block’s mean count over the preceding 12 months. A regularized global–local prior shrinks block intercepts toward an estimated common intercept. |

Both specifications use self and adjacent-block log-count predictors at lags 1 and 2, one latent factor and the same zero-centered graph shrinkage prior. The graph gives 6,416 directed coefficient terms across the two lags.

The analysis uses 2010 for lag history, 2011–2013 for training, 2014 for validation and 2015 for evaluation. At each monthly forecast origin, the predictors use counts observed through the previous month. The GLS filter assimilates the new counts after forecasting. The pilot already examined the 2015 outcomes.

The standard PNAR competitors use pooled or block-specific coefficients at orders 1 and 2. Two additional pooled variants include the same trailing-year predictor as adaptive GLS. The report compares both GLS specifications with the validation-selected PNAR model from each family and includes individual candidate scores. The PNAR output records numerical instability when fitting sparse blocks.

The archived counts, graph, earlier small-panel runs and data provenance are in the [Chicago data and EDA archive](../README.md).
