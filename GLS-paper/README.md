# Structured global–local shrinkage for dynamic count networks

[Manuscript workflow](manuscript/README.md) covers the four experiments and three applications in presentation order. Use it to rebuild the December tables or check which comparisons still need new fits.

GLSS is the sparse summary of the GLS model in the R package `bdynets`. GLS estimates how counts on one link help predict later counts on another and how those relationships vary over time. Decoupled shrinkage and selection (DSS) projects the fitted model onto a smaller set of lagged predictors.

See [running adaptive GLS on a second machine](remote-README.md) for the frozen Study 2–4 transfer and the PeMS command.

## Install from GitHub

<a id="linux-installation"></a>

Use R 4.1 or later and C/C++17 build tools. For paper replication start from a checkout and run the shared setup once on each machine. Run these commands from the repository root. Skip the first two lines if the checkout already exists.

```sh
git clone https://github.com/sj156/bdynets.git
cd bdynets
Rscript --vanilla GLS-paper/setup_environment.R
Rscript --vanilla GLS-paper/setup_environment.R --check
```

The setup installs missing dependencies and builds `bdynets` in the R user library. Repeating setup checks the source, R runtime, Rcpp version and installed files before compiling. An unverified manual installation may need one build even if it has the same version number. `--check` only verifies. Use `--rebuild` to force a new build, for example after changing compiler flags.

The Divvy study shares this installation across result directories. Its `--action=setup` is an alternative first setup for that application. Use `--library=/path/to/library` for an isolated installation and pass it to the Divvy driver on subsequent calls. Other paper drivers use the standard R library search path. Set `R_LIBS` to include a custom library before starting those drivers. Private libraries for older studies and standalone transfer bundles preserve their historical environments.

## Select lagged relationships and forecast counts

This example simulates eight directed links around a square. It fits GLS, uses a validation window to select relationships for GLSS, and scores rolling forecasts on held-out counts.

```r
library(bdynets)
demo <- gls_run_multihop_example("smoke", side = 2L)
sum(demo$dss$d > 0)  # Number of retained lagged relationships
demo$scores[, c("Model", "MAECount", "Coverage95")]
```

The first line after fitting counts the retained lagged relationships. The table shows mean absolute error in counts and empirical coverage of the 95% predictive interval. This example uses short chains. For posterior inference, check mixing and effective sample size. [GLS fitting guide](../bdynets/GLS.md)

## Reproduce the experiments

Once the shared environment is ready, plan the intended study. Add `--neural` to setup only for studies requiring R torch and LibTorch.

```sh
RESULTS="$PWD/results"
Rscript GLS-paper/tools/study1-gls.R --action=plan --cores=12 --results-dir="$RESULTS"
```

Study 1 planning can generate missing simulated data. Each guide gives the separate GLS and competitor commands, how to resume, and how to produce its report. Use the same results parent for both groups. Study 2 adds `--directed-grid` to setup and Study 4 adds `--sign-reversal`. Rendering HTML reports requires Pandoc, rmarkdown and knitr.

| Experiment | Design and question |
| --- | --- |
| [Study 1 · Graph error](study1-README.md) | The same signed-parent counts are analyzed under correct and displaced links. How does graph error affect prediction and neighbor recovery? |
| [Study 2 · Directed grid](study2-README.md) | Vary signal strength, propagation distance and time variation on a road network. When can GLSS recover the active relationships? |
| [Study 3 · Upstream surges](study3-README.md) | Compare matched surge conditions. When does an upstream count improve the next downstream forecast? |
| [Study 4 · Sign reversal](study4-README.md) | Reverse a lag coefficient during the series. Can the model recover the change and retain forecast accuracy after selection? |

### Fit the GLS family

The GLS family compares vanilla and adaptive models on the same panels. For the existing MCMC archive, the comparison uses saved vanilla fits or published summaries and runs the adaptive model. Each posterior supplies both a continuous GLS forecast and its GLSS projection. A fresh replication can fit both models. Adaptive GLS shrinks the series intercepts toward an estimated common level. Each calendar coefficient has a common mean and an estimated between-series variance. Adaptive rank-one fits sample the discount with the factor path integrated out. The intercept slab and global prior scale are both 0.5. Lag predictors, graph priors and forecast windows follow the original study designs.

| Launcher | Additional adaptive fits in the full profile |
| --- | --- |
| [Study 1](study1-README.md) | 100 fits on the original 50 replicates under two maps |
| [Study 2](study2-README.md) | 30 signal-strength fits and 240 paired-grid fits with the static physical and both dynamic specifications |
| [Study 3](study3-README.md) | 400 full-network and own-history fits on 200 panels |
| [Study 4](study4-README.md) | 200 fits across four sign-reversal strengths |

Use the same commands as before. Each synthetic model uses four independent chains. The Divvy workstation command uses ten concurrent chains per adaptive fit. For example, from the repository root:

```sh
ROOT=/Volumes/MCMC/GLS
Rscript GLS-paper/tools/study1-gls.R --action=plan --cores=12 --results-dir="$ROOT"
Rscript GLS-paper/tools/study2-gls.R --action=plan --cores=12 --results-dir="$ROOT"
Rscript GLS-paper/tools/divvy-gls.R --action=plan --cores=10 --results-dir="$ROOT"
```

Use `--action=run` for sampling and `--action=report` for the paired summaries. The study drivers also accept `--model=vanilla` or `--model=adaptive` for a single arm. They keep each arm’s MCMC files separately and recognize the original split data and result directories on the MCMC volume for Studies 1 and 2. The archived vanilla Study 1 fit used an earlier sampler. The paired comparison records this difference. Use separate package installations to preserve the sampler environment for in-progress checkpoints.

## Reproduce the application case studies

**Chicago Divvy, three-method study.** The [replication guide](applications/divvy/study/README.md) covers GLS, adaptive GLS and GLSS on 24 routes. Start with `Rscript --vanilla GLS-paper/tools/divvy-study.R --action=plan --profile=publication`. The [study design](applications/divvy/study/DESIGN.md) separates annual smoothing, three-hour forecasts and direct 24-hour forecasts. The launcher also supports a small pilot and a read-only reconstruction of the archived scores.

<details>
<summary>Historical Divvy benchmark with external competitors</summary>

**Earlier comparison.** The retrospective fit uses all 260 workdays of a year to smooth lag effects on 24 origin–destination routes. Separate summer fits compare GLSS and seven competitors at one-step and 24-hour horizons. Both horizons run by default. The full checkout includes the aggregate data and lag history.

From the repository root, run the following in the same terminal. Choose core budgets for your machine. The commands below fit the two groups sequentially; each launcher parallelizes its own jobs.

```sh
RESULTS="$PWD/results"
Rscript GLS-paper/tools/divvy-case-study.R --action=data
Rscript GLS-paper/tools/divvy-gls.R --action=plan --cores=20 --results-dir="$RESULTS"
Rscript GLS-paper/tools/divvy-competitors.R --action=plan --cores=38 --results-dir="$RESULTS"
Rscript GLS-paper/tools/divvy-gls.R --action=run --cores=20 --results-dir="$RESULTS"
Rscript GLS-paper/tools/divvy-competitors.R --action=run --cores=38 --results-dir="$RESULTS"
Rscript GLS-paper/tools/divvy-case-study.R --action=report --results-dir="$RESULTS"
```

Open `$RESULTS/divvy-summer/reports/both-horizons-comparison.csv` for the five forecast metrics and `$RESULTS/divvy-summer/annual-gls/` for the smoothed coefficients and neighbor map. The workstation guide includes concurrent launch commands, checkpoint reuse, and the paired comparison by route and workday. [Divvy workstation guide](applications/divvy/workstation/README.md)

</details>

**Chicago burglary.** Vanilla GLS and adaptive GLS each use ten chains to forecast monthly counts on 552 blocks. The competitor driver fits six PNAR specifications. From the repository root, use the same results parent for both drivers. [Chicago workstation guide](applications/chicago-crime/formal/README.md)

```sh
RESULTS="$PWD/results"
Rscript GLS-paper/tools/chicago-gls.R --action=run --results-dir="$RESULTS" --cores=10
Rscript GLS-paper/tools/chicago-competitors.R --action=run --results-dir="$RESULTS" --cores=6
Rscript GLS-paper/tools/chicago-gls.R --action=report --results-dir="$RESULTS" --cores=1
```

**Orange County PeMS.** [PeMS launcher guide](applications/pems/README.md) · [Archived GLSS comparison](applications/pems/workstation/README.md). The pilot fits adaptive and vanilla GLS on 12 detectors. Only adaptive GLS receives the five-workday same-slot average. The competitor driver runs standard PNAR(1), PNAR(2), sa-PGSS, Graph WaveNet and STGCN. PeMS neural jobs use CUDA PyTorch.

```sh
RESULTS="$PWD/results-pilot"
Rscript GLS-paper/tools/pems-gls.R --action=run --profile=pilot --results-dir="$RESULTS" --cores=3
Rscript GLS-paper/tools/pems-competitors.R --action=run --profile=pilot --results-dir="$RESULTS" --cores=6
Rscript GLS-paper/tools/pems-gls.R --action=report --profile=pilot --results-dir="$RESULTS" --cores=1
```

<a id="cases-for-collaborator-review"></a>

**One-day traffic walkthroughs.** The bundled Divvy example forecasts departures on six OD links. The PeMS example forecasts five-minute flow at four adjacent US-101 northbound stations. [Divvy report](reports/divvy.Rmd) · [PeMS report](reports/pems.Rmd)

<details>
<summary>Run either one-day walkthrough from the raw data</summary>

For a sparse checkout, add the input directories for the cases you want to run. The full repository archive already contains them.

```sh
git sparse-checkout add examples/DivvyBike/data/raw examples/pems-flow/data/raw
```

Both preparations read the repository’s raw example files, choose series using the training period, and write a prepared count panel and a count plot. Run the following for either `divvy` or `pems`. The default competitors are PNAR(1) and PNAR(2). The example also requests sa-PGSS and Graph WaveNet.

```sh
case_id=divvy
export RESULTS="$HOME/bdynets-results/gls-smoke"
mkdir -p "$RESULTS"
Rscript "GLS-paper/applications/$case_id/prepare.R" --output="$RESULTS/$case_id-prepared.rds"
Rscript GLS-paper/applications/run.R --action=run --profile=smoke --cores=2 \
  --benchmarks=pnar1,pnar2,sa-pgss,graph-wavenet --chunk-size=100 --checkpoint-every=100 \
  --input="$RESULTS/$case_id-prepared.rds" --output="$RESULTS/$case_id"
Rscript GLS-paper/applications/run.R --action=report --output="$RESULTS/$case_id"
Rscript GLS-paper/reports/render.R "$case_id" "$RESULTS/$case_id" "$RESULTS/reports"
```

Use `--action=plan` to inspect settings before fitting. To restart an interrupted application, repeat its fit command with `--action=resume` and the same inputs and settings. The application fits the training window, selects the DSS projection on validation, and compares sequential one-step forecasts on the test window. Compact outputs include cell-wise predictive summaries, diagnostics, selection and provenance. `--retention=draws` additionally saves predictive draws. The historical [application launcher](run_application.R) retains its original output convention.

The legacy neural adapter requires Python with NumPy and PyTorch. Set `BDYNETS_PYTHON` to the appropriate executable.

</details>

<a id="directed-grid-simulation"></a>
<a id="prepared-data-application"></a>
<a id="divvy-experiment-archive"></a>

**Replication resources.** [Directed-grid manuscript runs](experiments/directed-grid/README.md) · [Archived projected-route Divvy analysis](REPLICATION.md#divvy-experiment-archive) · [Use your own count data](REPLICATION.md#prepared-data-application) · [Workers, checkpoints and draws](REPLICATION.md#workers-and-saved-draws)
