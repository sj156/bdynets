# PeMS freeway traffic

Forecast traffic every 15 minutes at 184 Orange County detectors. The models use June 1–10, 2026 for fitting and June 11, 12 and 15 for updates. The forecast period is June 16–18.

## Step 1. Set up the study

Run this command from the repository root. If you downloaded the ZIP, open the extracted `four-models` folder instead.

```sh
cd GLS-paper/applications/four-models
```

Install the [R packages](README.md#r-packages). The default run needs no Python environment. Allow about **89 GiB** of free space, including a 12 GiB reserve.

## Step 2. Check the plan

The launcher saves results in `~/bdynets-four-9023/run-pems-8chains`. To change the location, add `--output=/absolute/path` to every launcher command.

```sh
Rscript --vanilla run-pems.R --profile=full --action=plan
Rscript --vanilla run-pems.R --profile=full --action=check
```

Look for **four jobs** on the `pemsFull` panel. Each uses eight chains. The check tests the software and available resources. Neither command starts a fit.

## Step 3. Run and review the forecasts

```sh
Rscript --vanilla run-pems.R --profile=full --action=run
```

Repeat the run command to resume after an interruption. To rebuild the CSV from saved results, use the report command.

```sh
Rscript --vanilla run-pems.R --profile=full --action=report
```

Both commands print the CSV path after `Scores and status`. Open that file under `full/reports/` and check `status` and `note` for warnings. Each completed job should have `n = 51544`. Quality checks exclude the same 1,448 detector readings from every model’s scores.

## Optional benchmarks

To run all 24 jobs, complete the [Python setup](README.md#python-for-neural-benchmarks) and add `--methods=all` to each command in Steps 2 and 3. To run a single group, follow the [count](count/README.md) or [neural](neural/README.md) instructions.

[Data quality and forecast dates](REFERENCE.md#data-and-forecast-windows) · [How to read the scores](REFERENCE.md#recovery-and-results)
