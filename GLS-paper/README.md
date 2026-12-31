# Adaptive global–local shrinkage for dynamic count networks

The [four-model launchers](applications/four-models/README.md) and
[Chicago workstations](applications/chicago-workstations/README.md) use
bdynets 0.3.0.9023. Preview the 32-job summer Divvy plan with

```sh
Rscript --vanilla GLS-paper/applications/four-models/run-divvy.R --action=plan
```

New full Divvy, PeMS and Chicago NB fits use eight chains each, retaining
160,000 posterior draws and selecting 16,000 forecasts per model.
`--cores` limits workers per method and defaults to eight. The launcher
automatically schedules one sampler per eight available cores on allocations
divisible by eight. Other allocations run one sampler at a time.
Post-processing always runs one model at a time.

The formal workday split remains 248 estimation slots and 96 validation
slots through July 31. After refitting on all 344 slots, score 168 August
origins. Only the tuning methods perform the inner split.

For an existing job, keep the original output path and use the same package
and launcher revision as the original run. From the repository root, extract
the ten-chain .9023 release to a fresh directory using

```sh
old=$(mktemp -d)
git archive 834474b bdynets GLS-paper/applications/chicago-workstations GLS-paper/applications/four-models | tar -xf - -C "$old"
```

For the .9022 summer workday release use `3cbba1a`. For the earlier Divvy calendar use `cbbbede`.
The relative package link for Chicago resolves inside the extracted tree.
Run the original command from the extracted launcher folder. Keep its
original absolute output path. New runs default to separate versioned roots.

For the [matched Chicago GLS and RE-GLS comparison](applications/chicago-workstations/README.md), run the following command from the repository root to preview ten GLS workers and two concurrent competitor workers. The full profile retains 200,000 posterior draws per model. Use the linked guide for dependencies, free space and the single-Mac or two-host run commands.

```sh
Rscript --vanilla GLS-paper/applications/chicago-workstations/run-mac.R --action=plan --cores=10 --competitor-cores=2
```

**Study inputs.** The checkout includes prepared [Divvy route counts](applications/divvy/), [2017 Chicago burglary panel](applications/chicago-workstations/data/), [earlier 2015 comparison](applications/chicago-crime/) and [PeMS freeway panels](applications/pems/). The simulation studies generate their own counts. See [panel dimensions and file links](../data/).

See the [Bay Area PeMS data and cleaning protocol](applications/pems/bay-area/README.md) for the 225-node directed freeway comparison.

GLS estimates how past counts at one site help predict later counts at another. Adaptive GLS combines separate own- and cross-lag shrinkage, a shared dynamic lag factor and common and graph-correlated disturbances. The default network summary screens posterior amplitudes. Optional GLSS uses decoupled shrinkage and selection (DSS) to summarize a fitted network with a subset of its lagged predictors. Selection can retain the entire network.

## Adaptive GLS pilots

Install this checkout of `bdynets` and run from the repository root. See
the [package guide](../bdynets/GLS.md#adaptive-gls) for new panels.

```sh
R CMD INSTALL bdynets
Rscript --vanilla GLS-paper/tools/adaptive-pilot.R --panel=s4-common-001 --sampler=original --seed=662000 --out=results/s4-common-001/original
Rscript --vanilla GLS-paper/tools/adaptive-pilot.R --panel=s4-common-001 --sampler=centered --seed=662000 --out=results/s4-common-001/centered
```

Each call reconstructs the panel and writes `metrics.csv` and `diagnostics.csv`
to a fresh output directory. Both arms use four chains by default, with
one process per chain when four cores are available. Use `--cores=2` to
run four chains on two workers, or `--cores=1` for serial execution. Set
`--chains=2` to reproduce the archived two-chain pilots. Each chain uses 80 warm-up
and 80 retained sweeps, direct Poisson counts and the same rank-one model.
The centered arm combines joint updates with 30 initial centering sweeps.
The original arm switches both changes off. No constraints persist into
retained draws. A shorter `--keep=8` is available for workflow checks.

| Study | Panel keys | First seed | Reported comparison |
| --- | --- | --- | --- |
| 1 | `s1-{correct,displaced}-00{1,2,3}` | 632000 + 100 times replicate | Test MAE averaged over three panels for each map |
| 3 | `s3-local-{off,on}-transmit-{off,on}` | 652000 | `event_mae` over 40 first downstream responses per setting |
| 4 | `s4-{common,partial}-001` | 662000 | Cell MAE and total MAE by reversal pattern |

Choose one value in each set of braces. The rank-one pilot used the
original arm with `--chains=2` and three seed pairs, incrementing the first seed by 100000
each time. Study 4 compared both arms with six seed pairs. Pass `--chains=2 --runs=3` or
`--chains=2 --runs=6` to repeat automatically from the first seed, keeping the
panel fixed. In addition to the per-seed diagnostics, repeated calls with
this option write `pooled-diagnostics.csv`. The Study 4 stability table
uses all twelve chains within each panel and arm. Compute the mean and
sample standard deviation across the six rows of `metrics.csv`.
The centered arm stabilized common-reversal forecasts, but graph
persistence and component amplitudes still mixed poorly. Neither the
directed grid in Study 2 nor the applications have a rank-one result here.

## Earlier working models

The simplified pooled specification is called **Pooled GLS**. The existing
drivers below still map `--model=adaptive`, `baseline_pooling = "adaptive"`
and archived adaptive rows to Pooled GLS. Historical files and checksums
retain those labels. The launchers below reproduce the earlier analyses.
Use the pilot runner above for the new model.

## Network selection

The default `GLS_SELECTION=amplitude` retains a source, target and lag when more than half of its training draws have a root mean square coefficient above 0.01. Squaring before averaging over time preserves associations that reverse sign. Forecasts always use the full fitted network. Validation observations update the forecasting state without tuning a selection path.

Set `export GLS_SELECTION=dss` to request the additional GLSS projection and its validation or reconstruction tables. Keep the same selection and count model for planning, fitting, resuming and reporting. Use a fresh results directory for each configuration. Earlier published GLSS scores refer to DSS. Historical replay and publication scripts expect the archived schema.

## Likelihood and chain schedules

The GLS launchers for Studies 1–4, Divvy, the 2015 Chicago comparison and PeMS default to negative binomial (NB) counts with Kowal's half-Cauchy prior on the shared size `r`. Set `GLS_COUNT_MODEL` in the shell before using the commands below. Child R processes inherit it.

| Shell setting | Likelihood | Prior |
| --- | --- | --- |
| `export GLS_COUNT_MODEL=kowal` (default when unset) | NB | Half-Cauchy with scale 10 on `r` |
| `export GLS_COUNT_MODEL=epinow2` | NB | Half-normal with scale 0.25 on `1/sqrt(r)` |
| `export GLS_COUNT_MODEL=poisson` | Poisson | No size parameter |

Install `bdynets` from this revision on each machine. The launchers use the package's compiled count kernels by default. The grid workers no longer build local C libraries. Use fresh output directories when changing the package or backend. Keep the same setting for planning, fitting, resuming and reporting. Use a separate results directory for each choice. Simulation generators, external benchmarks and historical replay checks retain their original specifications.

For NB, forecasts pair each intensity `mu` with its size draw. The conditional variance is `mu + mu^2/r` and the DSS Fisher weight is `mu/(1 + mu/r)`. Poisson uses working sizes during fitting and a Poisson predictive distribution. Its DSS weight is `mu`. Both use the Poisson reference filter. See the [package guide](../bdynets/GLS.md) for implementation details.

Pilot profiles run 15,000 iterations per chain including 5,000 warmup. Thinning and prediction subsampling are separate settings. Full and smoke budgets are unchanged. Archived Poisson results are kept for reproducibility.

| Task | Start here |
| --- | --- |
| Fit the three applications | [Divvy](applications/divvy/study/README.md) · [Chicago burglaries, 2015](applications/chicago-crime/study/README.md) · [PeMS](applications/pems/study/README.md) |
| Run a simulation study | [Experiments](#reproduce-the-experiments) |
| Rebuild tables from saved results | [Manuscript workflow](manuscript/README.md) |
| Run on another machine | [Setup and job transfer](remote-README.md) |
| Fit your own panel | [Prepared inputs](REPLICATION.md#prepared-data-application) · [Package API](../bdynets/GLS.md) |

## Install from GitHub

<a id="linux-installation"></a>

Use R 4.1 or later, C and C++17 build tools, and Pandoc for HTML reports. Run the commands from the **repository root**, the directory containing both `GLS-paper/` and `bdynets/`. If you already have the checkout, skip the first two lines.

```sh
git -c core.autocrlf=false clone https://github.com/sj156/bdynets.git
cd bdynets
Rscript --vanilla GLS-paper/setup_environment.R
Rscript --vanilla GLS-paper/setup_environment.R --check
```

Run setup once per machine. It installs missing R dependencies and builds the local package in the R user library. The three applications share that build across result directories. Repeating setup reuses a matching build. The `--check` flag only verifies it. After changing the checkout or R runtime, rerun setup if verification fails. Use `--rebuild` to force recompilation after changing compiler settings.

For a custom library, pass the same `--library=/absolute/path` to setup and each application command. For simulation scripts that use the R search path, include that directory in `R_LIBS`. [Platform prerequisites](REPLICATION.md#environment)

## Local checks and formal application runs

From the repository root, use the `short` profile to check both applications locally.
Each model uses four chains with 400 iterations and 200 warmup iterations per
chain. Both scripts check the inputs, run the fits and render the reports.
Use these short chains for testing only.

```sh
bash GLS-paper/tools/divvy-batch.sh short "$PWD/results/check-divvy" 4
bash GLS-paper/tools/chicago-batch.sh short "$PWD/results/check-chicago" 4
```

For formal inference, run one command per Mac mini. Use a fresh results
directory on a volume with room for draws and checkpoints. Divvy alone
requires about 40 GiB for draws. The final argument limits concurrent chains.
Each batch uses the current checkout and can be restarted with the same command.
The defaults are NB with the Kowal prior and posterior amplitude screening.

```sh
bash GLS-paper/tools/divvy-batch.sh publication "$PWD/results/divvy-nb-amplitude" 10
bash GLS-paper/tools/chicago-batch.sh full "$PWD/results/chicago-nb-amplitude" 10
```

The reports are `publication/reports/Divvy.html` and
`chicago-crime/full/reports/Chicago.html` under the respective results
directories. Inspect the chain diagnostics and `screen.csv` before
interpreting individual links. To use an isolated package library, set
`DIVVY_LIBRARY` or `CHICAGO_LIBRARY` to an absolute path.

## Reproduce the application case studies

See [application results](applications/RESULTS.md) for the common folder layout, competitor commands and restart instructions.

Divvy defaults to a publication plan. The following commands preview the **full schedules** without fitting models. They use the checked-in inputs directly. No manual archive transfer, competitor jobs or GPU is required.

```sh
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=plan --profile=publication --results-dir="$PWD/results/divvy-study" --cores=10
Rscript --vanilla GLS-paper/tools/chicago-study.R --action=plan --profile=full --results-dir="$PWD/results" --cores=10
Rscript --vanilla GLS-paper/tools/pems-study.R --action=plan --profile=full --results-dir="$PWD/results/pems/full" --cores=10
```

| Application and commands | What runs | Full report under the repository root |
| --- | --- | --- |
| [Divvy](applications/divvy/study/README.md) | Annual smoothing, then three-hour and direct 24-hour forecasts on 24 routes. Use `--jobs=all` with `--action=run`. | `results/divvy-study/publication/reports/Divvy.html` |
| [Chicago burglaries, 2015](applications/chicago-crime/study/README.md) | Monthly forecasts for 552 census block groups. Update states through 2014 and evaluate on 2015. | `results/chicago-crime/full/reports/Chicago.html` |
| [PeMS](applications/pems/study/README.md) | Quarter-hour forecasts on the Orange County freeway network. The pilot uses 12 detectors and the full study fits 184. | `results/pems/full/pems/reports/study/PeMS.html` |

Each task fits GLS and Pooled GLS. Optional GLSS uses the vanilla GLS draws, giving six MCMC fits for Divvy and two each for Chicago and PeMS. The historical Divvy forecast tasks use a previously selected full network, so GLS and GLSS give identical forecasts at both horizons.

Follow the [formal Divvy workflow](applications/divvy/study/README.md#run-the-full-study) and check its fixed inputs with `--action=check`. [Chicago 2015](applications/chicago-crime/study/README.md#check-inputs-and-settings) and [PeMS](applications/pems/study/README.md#run-the-pilot) use `--action=data`. A Divvy plan can write a schedule, a Chicago plan only prints it, and a PeMS plan also prepares the panel and audit tables. Give each PeMS profile and seed a separate results parent.

Use `--action=run` to fit and `--action=report` to render. Repeat the original run command to resume. Keep the revision, installation and results paths fixed. The core budget limits concurrent workers. Review chain diagnostics and predictive coverage before interpreting the results.

The [application guide](applications/RESULTS.md) covers vanilla GLS, GLSS projections, competitors and the shared results layout for Divvy, Chicago crime and PeMS.

## Reproduce the experiments

Use the simulation guides for experiment-specific commands, competitor jobs and reports. Each study shares its simulated panels across methods.

| Experiment | Design | Additional Pooled GLS fits in the full schedule |
| --- | --- | ---: |
| [Study 1 · Graph error](study1-README.md) | Compare correct and displaced maps on 50 panels. | 100 |
| [Study 2 · Directed grid](study2-README.md) | Vary signal strength, propagation distance and coefficient dynamics. | 30 + 240 |
| [Study 3 · Upstream surges](study3-README.md) | Compare full-network and own-history forecasts on 200 panels. | 400 |
| [Study 4 · Sign reversal](study4-README.md) | Track a change in sign across four signal strengths. | 200 |

All four standard studies follow the Study 1 syntax. Set `N` to one study number, then use the same results parent throughout. The following commands show the full workflow. For the focused analyses see the [Study 1 map comparison](study1-README.md#does-knowing-the-map-improve-gls), [Study 2 demo](experiments/study2-pilot/demo.md), [Study 3 surge comparison](experiments/03-surges/publication/README.md) and [Study 4 matched reversals](experiments/04-sign-reversal/publication/README.md).

```sh
N=1
RESULTS="$PWD/results"
Rscript GLS-paper/tools/study${N}-gls.R --action=data --results-dir="$RESULTS" --cores=1
Rscript GLS-paper/tools/study${N}-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study${N}-competitors.R --action=plan --results-dir="$RESULTS" --cores=40
Rscript GLS-paper/tools/study${N}-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study${N}-competitors.R --action=run --results-dir="$RESULTS" --cores=40
Rscript GLS-paper/tools/study${N}-gls.R --action=report --results-dir="$RESULTS" --cores=1
```

Adjust the budgets to the available cores. Study 1 planning can generate missing panels. Studies 2–4 print the plan without fitting or generating panels. The GLS driver handles joint reporting. Standalone report scripts remain available for older workflows.

Use the same results parent for the GLS and competitor drivers. Add `--directed-grid` to setup for Study 2, `--sign-reversal` for Study 4, and `--neural` when a study requires R torch and LibTorch. See the [experiment index](experiments/README.md) and [report templates](reports/).

### Fit the GLS family

The GLS simulation drivers accept `--model=vanilla` or `--model=adaptive` to select one model. For the historical comparisons, the launchers can use saved vanilla fits or summaries alongside new Pooled GLS fits. The original Study 1 vanilla fits used an earlier sampler. Preserve that installation when resuming old checkpoints. See [Studies 2–4 on Linux](remote-README.md) for the frozen transfer workflow.

## Select lagged relationships and forecast counts

This example simulates eight directed links around a square. It fits GLS, screens relationships using training draws, and scores rolling forecasts on held-out counts.

```r
library(bdynets)
demo <- gls_run_multihop_example("smoke", side = 2L)
sum(demo$screen$selected)  # Number of retained lagged relationships
demo$scores[, c("Model", "MAECount", "Coverage95")]
```

The first line after fitting counts the retained lagged relationships. The table shows mean absolute error in counts and empirical coverage of the 95% predictive interval. This example uses short chains. For posterior inference, check mixing and effective sample size. [GLS fitting guide](../bdynets/GLS.md)

## Earlier examples and archives

<a id="cases-for-collaborator-review"></a>

**One-day traffic walkthrough.** The PeMS example forecasts five-minute flow at four adjacent US-101 northbound stations. [PeMS report](reports/pems.Rmd)

<details>
<summary>Run the PeMS walkthrough from the raw data</summary>

This earlier walkthrough uses [local mapping inputs](../data/raw/). The compact paper panels above are included.

```sh
python3 data/setup.py pems --from-dir /path/to/authorized-copy
```

The preparation reads the local source files, chooses series using the training period, and writes a prepared count panel and a count plot. The default competitors are PNAR(1) and PNAR(2). The example also requests sa-PGSS and Graph WaveNet.

```sh
case_id=pems
export RESULTS="$HOME/bdynets-results/gls-smoke"
mkdir -p "$RESULTS"
Rscript "GLS-paper/applications/$case_id/prepare.R" --output="$RESULTS/$case_id-prepared.rds"
Rscript GLS-paper/applications/run.R --action=run --profile=smoke --cores=2 \
  --benchmarks=pnar1,pnar2,sa-pgss,graph-wavenet --chunk-size=100 --checkpoint-every=100 \
  --input="$RESULTS/$case_id-prepared.rds" --output="$RESULTS/$case_id"
Rscript GLS-paper/applications/run.R --action=report --output="$RESULTS/$case_id"
Rscript GLS-paper/reports/render.R "$case_id" "$RESULTS/$case_id" "$RESULTS/reports"
```

Use `--action=plan` to inspect settings before fitting. To restart an interrupted application, repeat its fit command with `--action=resume` and the same inputs and settings. The application fits the training window, screens posterior amplitudes, optionally selects a DSS projection on validation, and compares sequential one-step forecasts on the test window. Compact outputs include cell-wise predictive summaries, diagnostics, selection and provenance. `--retention=draws` additionally saves predictive draws. The historical [application launcher](run_application.R) retains its original output convention.

For Graph WaveNet, install R torch and LibTorch with `Rscript GLS-paper/setup_environment.R --neural`.

</details>

<a id="directed-grid-simulation"></a>
<a id="prepared-data-application"></a>
<a id="divvy-experiment-archive"></a>

**Replication resources.** [Directed-grid manuscript runs](experiments/directed-grid/README.md) · [Formal Divvy study](applications/divvy/README.md) · [Use your own count data](REPLICATION.md#prepared-data-application) · [Workers, checkpoints and draws](REPLICATION.md#workers-and-saved-draws)
