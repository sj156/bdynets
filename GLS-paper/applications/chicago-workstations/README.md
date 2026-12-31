# Chicago burglaries · Poisson models

Forecast monthly burglaries in 552 Chicago census block groups in 2017. This launcher compares Poisson GLS and RE-GLS with the benchmarks. For the other two models, see the [negative binomial guide](../four-models/CHICAGO-NB.md).

<a id="formal-comparison-on-one-mac"></a>

## Step 1. Set up the study

Run this command from the repository root. If you downloaded the ZIP, open the extracted `chicago-workstations` folder instead.

```sh
cd GLS-paper/applications/chicago-workstations
```

On one Mac, allow **eight physical cores** and about **110 GB** of free space. Use R 4.1 or later, `make`, a C++17 compiler and Python 3. [Install the R and Python dependencies](REFERENCE.md#install-dependencies) once. The launcher builds its own copy of bdynets. If you use both ZIPs, extract them into the same parent folder so the links between guides work.

To divide the work between two machines, follow the [two-workstation instructions](#two-workstations) below.

## Step 2. Check the plan

The launcher saves results in `~/bdynets-chicago-9023/one-mac-8chains`. To change the location, add `--output=/absolute/path` to every launcher command.

```sh
Rscript --vanilla run-mac.R --profile=full --action=plan --cores=8
Rscript --vanilla run-mac.R --profile=full --action=check --cores=8
```

Expect **22 jobs** across two batches. GLS and RE-GLS run in sequence with eight chains each. The check tests the software and available cores. Neither command starts a fit.

## Step 3. Run and review the forecasts

```sh
Rscript --vanilla run-mac.R --profile=full --action=run --cores=8
```

Repeat the run command to resume after an interruption. To rebuild the HTML report from saved results, use the report command.

```sh
Rscript --vanilla run-mac.R --profile=full --action=report --cores=8
```

Open the printed path ending in `large/index.html`. Check `jobs.csv` for failures and `sampling.csv` for convergence warnings. The [report](REPORTING.md) compares forecasts for 6,624 site-months in `scores.csv`.

For a comparison with negative binomial models, [rescore the saved Poisson forecasts](../four-models/CHICAGO-NB.md#compare-all-four-chicago-models) so all four models use the same scoring rules.

## Two workstations

Use the same release on both hosts. Allow eight cores and about 70 GB free on each. Keep `--profile=full` in every command. The individual scripts default to a short software check.

**Mac mini** runs GLS and the count benchmarks in `~/bdynets-chicago-9023/mac-mini-8chains`.

```sh
Rscript --vanilla mac-mini.R --profile=full --action=run --cores=8
Rscript --vanilla mac-mini.R --profile=full --action=collect
```

**Linux** runs RE-GLS and the neural models in `~/bdynets-chicago-9023/linux-8chains`.

```sh
Rscript --vanilla linux.R --profile=full --action=run --cores=8
Rscript --vanilla linux.R --profile=full --action=collect
```

[Combine the portable folders and build the report](REPORTING.md#collect-and-merge-across-hosts). Keep both original chain stores in place.

[Software checks](REFERENCE.md#software-checks) · [Parallel benchmarks and restarts](REFERENCE.md#resources-and-restarts) · [Count benchmarks](count/README.md) · [Neural benchmarks](neural/README.md)
