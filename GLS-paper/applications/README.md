# GLS application launchers

## Two-discount reruns

Use the [two-discount launcher](two-discounts/README.md) for Chicago, annual Divvy and PeMS with bdynets 0.3.0.9025. Each full model runs eight parallel chains with 300 warmup sweeps and 20,000 retained draws per chain. One command runs both Poisson and negative binomial GLS and RE-GLS.

## Earlier single-discount studies

### Step 1. Choose an application

Each guide gives the commands for one study, the output folder and the number of forecasts to expect.

| Application | Forecasts | Launcher guide |
| --- | --- | --- |
| Divvy bike trips | Three-hour counts on 24 routes, August 2026 workdays | [Four GLS models and benchmarks](four-models/DIVVY.md) |
| PeMS freeway traffic | Quarter-hour counts at 184 detectors, June 16–18, 2026 | [Four GLS models](four-models/PEMS.md) |
| Chicago burglaries | Monthly counts in 552 census block groups, 2017 | [Poisson and benchmarks](chicago-workstations/README.md) · [Negative binomial](four-models/CHICAGO-NB.md) |

For **all four Chicago models**, run both studies in separate folders. Then [score the saved Poisson forecasts](four-models/CHICAGO-NB.md#compare-all-four-chicago-models) using the same rules as the negative binomial forecasts.

### Step 2. Check the study before fitting

Open the guide in the table. Install the dependencies, then run its `plan` and `check` commands. Verify the jobs, output folder and available disk space. Both commands stop before fitting.

Each full Bayesian fit runs **eight chains**. Each chain has 3,000 warmup sweeps and 20,000 retained draws. Each model uses 16,000 draws for prediction.

### Step 3. Run and review

Use the guide's `run` command. To resume, repeat it with the same code and output folder. To read saved results without fitting, use `report`. Inspect failed jobs and convergence warnings before comparing forecasts.

## Earlier studies and data

The [annual Divvy study](divvy/README.md), [earlier Orange County analyses](pems/README.md) and [Chicago 2015 benchmarks](chicago-crime/README.md) use their own scripts and settings. See [earlier releases](../WORKFLOWS.md#resume-an-earlier-release) for checkpoint recovery and [Bay Area data checks](pems/bay-area/README.md) for the 225-group sensitivity panel.
