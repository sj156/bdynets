# Divvy and PeMS count benchmarks

Follow the [R setup instructions](../README.md#r-packages), then run these commands from `four-models/`. These benchmarks use R only.

## Step 1. Check the code and preview the jobs

```sh
Rscript --vanilla count/check.R
Rscript --vanilla run-divvy.R --profile=full --methods=counts --action=plan
```

The first command tests a small simulated panel. The second lists the jobs without fitting them.

## Step 2. Run or resume

```sh
Rscript --vanilla run-divvy.R --profile=full --methods=counts --action=run
```

This runs all 19 Divvy reference and count jobs. For the 11 PeMS jobs, replace `run-divvy.R` with `run-pems.R` throughout. To run only the tuned models, use `--methods=pnar,ridge,lasso`.

Repeat the same run command after an interruption. Add `--cores=4` to limit each method to four workers. Only separate site fits run in parallel.

## Step 3. Review the scores

```sh
Rscript --vanilla run-divvy.R --profile=full --methods=counts --action=report
```

Open the CSV printed by the launcher. The default reports are under `~/bdynets-four-9023/divvy-summer-workdays-8chains/full/reports/` or `~/bdynets-four-9023/run-pems-8chains/full/reports/`. Check failed jobs and instability warnings before comparing errors. Each completed job saves its predictions and tuning details in `result.rds`.

<details>
<summary>Models and validation</summary>

- `baseline-pool` shares an intercept, calendar effects and available history across receivers. `own-pool` adds all own lags.
- `pnar` chooses the lag order and pooling rule by validation MAE. Each offset adds one own lag and one graph average. For example, `pnar2-pool` shares coefficients and `pnar2-site` fits each receiver separately.
- `ridge` and `lasso` use each receiver’s admitted source and lag columns, calendar and history. Validation MAE selects one penalty across sites.
- `seasonal` and `persistence` are reference forecasts supplied by the launcher.

Divvy uses offsets 1, 2, 3, 4, 8 and 56 on the full three-hour clock. Outcomes exclude weekends, June 19 and July 3. Tuning uses 248 slots through July 15 and validates on the final 96 slots of July 2026. PeMS uses offsets 1 and 480 and validates on the last 192 training rows.

The engine standardizes each `log1p` lag using the fitting rows before applying the graph weights. Rows of the graph identify receivers and columns identify sources. During tuning it centers history on the same fitting rows. Only quality-approved cells enter validation and test scores. The selected model refits on all training rows.

The penalty scales the site’s mean negative Poisson log likelihood by dividing by `max(1, mean training count)`. Ridge adds half the squared L2 norm of the slopes times the penalty, and lasso uses the L1 norm. The intercept is unpenalized. Full runs use 13 log-spaced penalties from 1 to 0.0001. Short checks use three. The KKT tolerance is 0.0001, with lasso magnitudes below 1e-8 treated as zero. All-zero series use a zero rate.

Inspect failed PNAR candidates in the tuning table. Numerical warnings and finite forecasts exceeding 1,000 times the site training maximum (floor one) are flagged without clipping the predictions.

For direct use, source [engine.R](engine.R) and call `run_count(d, method, profile, seed, cores)`. Fits are deterministic. The result contains a test-row by receiver matrix `mu` and `metadata`. Source [tests.R](tests.R) as well to run `check_count_panel(d, profile = "full")`.

</details>
