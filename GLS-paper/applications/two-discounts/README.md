# Two-discount GLS applications

Use this launcher for Chicago, annual Divvy and the 184-detector PeMS panel. Each full model uses **eight parallel chains with 300 warmup sweeps and 20,000 retained draws per chain**. The four models run sequentially with one worker core per chain. Forecasting and diagnostics use at most eight workers.

## Run Chicago

Start in the repository root on macOS or Linux with R 4.1 or newer, C++17 build tools and eight available cores. Keep the adjacent `four-models` folder in place. The runner uses its frozen Chicago and PeMS panels, build helpers, trace reader and forecast code. It builds the bundled **bdynets 0.3.0.9025** from commit `fcf9b63` offline in a private library. Install missing R dependencies first.

```r
install.packages(c("posterior", "BayesLogit", "digest", "filelock", "curl",
                   "data.table", "ggplot2", "jsonlite", "magrittr", "Rcpp", "matrixStats"))
```

Set the job store once. Use a fresh location and keep the drive mounted. The parent directory must exist. For example, on a Mac with a drive named MCMC, set `store="/Volumes/MCMC/bdynets-two-9025"`.

```sh
runner=GLS-paper/applications/two-discounts/run.R
store="$HOME/bdynets-two-9025"
Rscript --vanilla "$runner" --panels=chicago --profile=full --storage="$store" --action=plan
Rscript --vanilla "$runner" --panels=chicago --profile=full --storage="$store" --action=check
Rscript --vanilla "$runner" --panels=chicago --profile=full --storage="$store" --action=run
```

`plan` validates inputs and prints the schedule without writing files. `check` also builds or verifies the library and checks model settings, CPU allocation and storage. Only `run` starts sampling. Repeat that exact command after an interruption. The default `--output` for the library and summary reports is `~/bdynets-two-9025`. Job storage defaults to the same location. Keep the same absolute job path, code, R and package versions for recovery.

The queue runs NB RE-GLS (`nb-re`), Poisson RE-GLS (`re`), NB GLS (`nb-gls`), then Poisson GLS (`gls`). Use e.g. `--methods=nb-re,re` for a subset. A panel lock prevents overlapping runs in the same store. Checkpoints are published every 100 sweeps. Completed jobs are verified and skipped. A changed configuration or damaged file stops the run.

## Other panels and budgets

| Panel | Training | Rolling one-step evaluation | Eligible counts | Full disk estimate |
| --- | --- | --- | ---: | ---: |
| `chicago` | 48 months in 2012–15 | 12 months in 2017, 552 block groups | 6,624 | 125 GiB |
| `divvy` | 344 three-hour slots in September–October 2025 | 1,992 slots on 249 workdays from November 2025 to October 2026, 24 routes | 47,808 | 62 GiB |
| `pems` | 768 quarter hours over eight workdays | 288 slots on June 16–18, 2026, 184 detectors | 51,544 | 80 GiB |

Estimates include four models before compression and temporary storage for one model at a time. Allow a further 12 GiB reserve. The launcher checks space before each model. The estimate counts an unfinished fit in full.

Chicago uses a binary symmetric adjacency matrix with 1,339 undirected edges. Each lag includes own counts and adjacent groups. All supplied edge affinities are one. Row normalization is derived from adjacency. The filter processes the 2016 observations before forecasting January 2017. Divvy lags are aligned on the complete three-hour calendar before selecting workdays. PeMS retains all detectors for fitting, updates through three intervening workdays and masks ineligible cells before computing either scores or totals.

With no panel selection the default `staged` profile runs Chicago and Divvy at full length, then runs a separate PeMS screen. Earlier full-panel PeMS pilots showed poor mixing. Check the screen before starting full PeMS. The following commands can be run separately with the same shell variables as above.

```sh
Rscript --vanilla "$runner" --panels=divvy --profile=full --storage="$store" --action=run
Rscript --vanilla "$runner" --panels=pems --profile=screen --storage="$store" --action=run
Rscript --vanilla "$runner" --panels=pems --profile=full --storage="$store" --action=run
```

| Profile | Warmup per chain | Retained per chain | Predictive draws per model |
| --- | ---: | ---: | ---: |
| `full` | 300 | 20,000 | 16,000 |
| `screen` | 900 | 1,500 | 512 |
| `smoke` | 4 | 8 | 16 |

Each profile has separate checkpoints. No short fit is extended into a full run. The full forecast uses 2,000 evenly spaced positions per chain. The MCMC base seed is 985000 and the forecast seed is 1005000. Each one-step forecast conditions on preceding observations. Filtering updates the joint level and lag moments while the training draws retain their original weights. Totals sum synchronized predictive counts within each draw. The reported mean integrates over the Gaussian state approximation.

## Review results

```sh
Rscript --vanilla "$runner" --panels=chicago --profile=full --storage="$store" --action=report
```

`report` checks completed draws, diagnostics and forecasts, lists pending jobs and rebuilds the selected summary CSV in `reports/` under the output directory. It can take time to verify large files. Each model directory, for example `$store/full/chicago/nb-re/`, contains the following outputs.

- `rolling.pdf` and `rolling.csv` compare observed totals with one-step predictive means and central 95% predictive intervals. `individual.csv` gives the corresponding eligible series and dates.
- `result.csv` includes mean errors, finite-ensemble corrected CRPS, coverage, width and interval score at both scales, plus cell-level negative log predictive density. Bias is forecast minus observation.
- `diagnostics/` contains scalar, effective lag coefficient and level path diagnostics, joint and marginal discount tables, chain-specific switch counts and boundary masses. Chain zero in the occupancy tables pools all eight chains.
- `fit.rds` points to the disk-backed posterior. `prediction.rds` indexes the forecast blocks and includes per-chain means. Preserve the complete job directory for verification and restart.

The lag discount ranges from 0.90 to 0.99 and the common level discount from 0.80 to 0.99, both by 0.01. Independent base masses are proportional to the eighteenth power of each value, giving a discrete truncated Beta(19, 1) prior. The projected scale is fixed at `log(2)/qnorm(.975)`, the dynamic loading scale at 0.25 and the common loading penalty at 1. The common level uses scale 0.35 and initial standard deviation 0.10. The NB size prior is `epinow2`.

Review mixing before interpreting scores. The summary flags missing diagnostics, R-hat above 1.01, bulk ESS below 400, tail ESS below 200 or a chain with no discount switches. A separate lower-bound warning applies when **at least 50%** of pooled draws lie within 0.02 of that discount's lower endpoint, inclusive. For a sensitivity analysis, add `--lag-lower=0.40` or `--level-lower=0.40`. These runs have distinct output paths. Keep the primary results for comparison.

## Test the workflow

The first command checks the design without sampling. The next two exercise all 12 models and verify the saved outputs. The very short chains are for software tests only. Expect mixing warnings.

```sh
Rscript --vanilla GLS-paper/applications/two-discounts/verify.R
Rscript --vanilla "$runner" --profile=smoke --action=run --storage="$store"
Rscript --vanilla GLS-paper/applications/two-discounts/verify.R "$store"
```
