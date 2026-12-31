# Chicago burglaries · Negative binomial models

Forecast monthly burglaries in 552 Chicago census block groups in 2017. This launcher fits GLS and RE-GLS with a negative binomial likelihood. The [Poisson launcher](../chicago-workstations/README.md) uses the same sites and months.

## Step 1. Set up the study

Run this command from the repository root. If you downloaded the ZIP, open the extracted `four-models` folder instead.

```sh
cd GLS-paper/applications/four-models
```

Install the [R packages](README.md#r-packages). Neither model requires Python. Allow about **82 GiB** of free space, including a 12 GiB reserve.

## Step 2. Check the plan

The launcher saves results in `~/bdynets-four-9023/chicago-nb-8chains`. To change the location, add `--output=/absolute/path` to every launcher command. Keep the Poisson results in their own folder.

```sh
Rscript --vanilla chicago-nb.R --profile=full --action=plan
Rscript --vanilla chicago-nb.R --profile=full --action=check
```

Look for **two jobs**, `nb-gls` and `nb-re`, on the `large` panel. Each uses eight chains. The check tests the software and available resources. Neither command starts a fit.

## Step 3. Run and review the forecasts

```sh
Rscript --vanilla chicago-nb.R --profile=full --action=run
```

Repeat the run command to resume after an interruption. To rebuild the CSV from saved results, use the report command.

```sh
Rscript --vanilla chicago-nb.R --profile=full --action=report
```

Both commands print the CSV path after `Scores and status`. Open that file under `full/reports/` and check `status` and `note` for warnings. Each completed job should have `n = 6624`, covering all 552 sites over 12 months.

## Compare all four Chicago models

After the [Poisson run](../chicago-workstations/README.md), return to `four-models`. The Poisson HTML report uses numerical integration, while the negative binomial report uses sampled rates and counts. Use the command below to score the saved Poisson forecasts with the same rules as the negative binomial models.

The example uses the default one-Mac input folder. Adjust it for your run and choose a **new** output folder outside the input folder.

```sh
Rscript --vanilla score-chicago.R --profile=full --cores=8 \
  --input="$HOME/bdynets-chicago-9023/one-mac-8chains" \
  --output="$HOME/chicago-poisson-scores-8chains"
```

Compare `gls` and `re` in `chicago-poisson-scores.csv` with `nb-gls` and `nb-re` in the CSV from Step 3. See [scoring results from two hosts or earlier runs](REFERENCE.md#chicago-poisson-scoring) for other input layouts.
