# Divvy bike trips

Forecast departures on 24 Chicago routes every three hours on August 2026 workdays. The models fit June and July counts and make 4,032 forecasts in August.

## Step 1. Set up the study

Run this command from the repository root. If you downloaded the ZIP, open the extracted `four-models` folder instead.

```sh
cd GLS-paper/applications/four-models
```

Install the [R packages and Python environment](README.md#r-packages). The neural benchmarks use Python. Allow about **29 GiB** of free space, including a 12 GiB reserve.

**Only need the four GLS models?** You can skip Python. Add `--methods=gls,re,nb-gls,nb-re` to each command in Steps 2 and 3.

## Step 2. Check the plan

The launcher saves results in `~/bdynets-four-9023/divvy-summer-workdays-8chains`. To change the location, add `--output=/absolute/path` to every launcher command.

```sh
Rscript --vanilla run-divvy.R --profile=full --action=plan
Rscript --vanilla run-divvy.R --profile=full --action=check
```

The default plan lists **32 jobs**. Neither command starts a fit.

- The four GLS models each use eight chains and all 344 training intervals.
- The 19 count and reference jobs and nine neural fits provide benchmarks. The July validation split applies only to benchmarks that need tuning.

## Step 3. Run and review the forecasts

```sh
Rscript --vanilla run-divvy.R --profile=full --action=run
```

Repeat the run command to resume after an interruption. To rebuild the CSV from saved results, use the report command.

```sh
Rscript --vanilla run-divvy.R --profile=full --action=report
```

Both commands print the CSV path after `Scores and status`. Open that file under `full/reports/` and check `status` and `note` for warnings. Each completed job should have `n = 4032`. Compare `MAE` and `RMSE` across methods. Only models with predictive distributions have interval scores.

[Workday calendar and validation](REFERENCE.md#divvy-summer-workdays) · [Count benchmarks](count/README.md) · [Neural benchmarks](neural/README.md)
