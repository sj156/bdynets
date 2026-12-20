# Reproduce the GLS analyses

For the current paper applications, start with the [shared setup](README.md#install-from-github) and follow the [Divvy](applications/divvy/study/README.md), [Chicago burglary](applications/chicago-crime/study/README.md) or [PeMS](applications/pems/study/README.md) guide. One verified package installation serves all three.

Run commands from the repository root. The examples use macOS or Linux paths. Keep the same absolute results path when resuming an unfinished job. The application guides specify which profiles can share a results parent.

## Manuscript tables and new runs

Run `Rscript --vanilla GLS-paper/manuscript/build.R /absolute/path/to/new-output` to rebuild the supported tables from frozen inputs. The [study and application index](manuscript/README.md) identifies the cohort, outstanding comparisons and executable checks. The older single-panel examples below are separate from the replicated studies.

## Environment

Use R 4.1 or later with C and C++17 build tools. On a Debian or Ubuntu machine
where you manage the system packages, these commands install the prerequisites.

```sh
sudo apt-get update
sudo apt-get install -y r-base r-base-dev build-essential pkg-config libcurl4-openssl-dev libssl-dev ca-certificates fonts-dejavu-core
```

Use Rtools matching your R release on Windows or the Xcode command line tools on
macOS. On a managed cluster, load the site's R and compiler environment first.
The [setup script](setup_environment.R) reads the package dependencies from
[DESCRIPTION](../bdynets/DESCRIPTION). To perform the same setup from R, run the following from
the repository root.

```r
source("GLS-paper/setup_environment.R")
setup_gls_environment()
```

For replicated comparisons, see the guides to [graph error](study1-README.md),
[both directed-grid subsections](study2-README.md), [upstream surges](study3-README.md)
and [sign reversal](study4-README.md). Each simulation has separate GLS and competitor scripts. Use `--action=plan` to review the workload and `--action=run` to fit the selected models.
Use setup_environment.R --neural for native R torch; Study 4 also requires
--sign-reversal for its pinned glmnet and native C++ PDP benchmark.
The manuscript's directed-grid simulation includes a signal-strength comparison and a paired distance-by-dynamics comparison. [Shared guide and result tables](experiments/directed-grid/README.md)

## Directed-grid simulation

For independent GLS and benchmark arms across 10 repetitions of both manuscript
subsections, use the [unified Study 2 guide](study2-README.md). It uses frozen
panels, learned Graph-Laplace physical affinity and parallel replicate workers.
The commands below retain the single-panel workflows.


### Signal strength and predictive benchmarking

The [signal-strength launcher](experiments/directed-grid/signal-strength/run.R) uses the package's
[directed-grid data generator](../bdynets/R/gls-simulation.R) and
[study functions](../bdynets/R/gls-study-api.R). The full profile uses the
settings in `gls_study_control("full")`. These commands preview the workload,
fit the study and rebuild its tables and figures from the saved draws.

```sh
Rscript --vanilla GLS-paper/run_simulation.R --action=plan --profile=full --cores=3
Rscript --vanilla GLS-paper/run_simulation.R --action=run --profile=full --cores=3 --output="$HOME/gls-grid-full"
Rscript --vanilla GLS-paper/run_simulation.R --action=report --output="$HOME/gls-grid-full"
```

The study saves `GLS_simulation_summary.rds`, the configuration, posterior draws,
tables, figures and benchmark inputs. Begin with `tables/predictive_performance.csv`
for test accuracy and `tables/pair_selection.csv` for recovery of the simulated
relationships. The launcher includes PNAR(1) and PNAR(2). Use the saved counts for sa-PGSS, STGCN and Graph WaveNet and collect all seven predictions. [Benchmark commands and archived scores](experiments/directed-grid/README.md#signal-strength-and-predictive-benchmarking)

### Propagation distance and coefficient dynamics

The eight-condition manuscript panel uses matched signal across four main conditions, Graph-Laplace shrinkage and validation-selected DSS. The guide includes the frozen results, data generator and external forecast comparisons. Current full Study 2 fits use four chains of 15,000 iterations with 5,000 warm-up iterations and `thin=1`. The unified driver repeats the same two-strength design with independent replicate seeds. Frozen historical results retain their original sampler settings. [Manuscript panel](experiments/directed-grid/README.md#propagation-distance-and-coefficient-dynamics) · [Multi-panel drivers](study2-README.md)

## Prepared-data application

**Try the general fitting workflow on example data.** This generator uses the
same eight-link example as the README and writes only the inputs available to
an analyst. The application uses `gls_fit_general()` with all 64 ordered link
pairs on this grid, including self and one-hop relationships. It selects
relationships on validation and makes sequential one-step-ahead predictions
on the test window.

```sh
Rscript --vanilla GLS-paper/data/generate_example_data.R "$HOME/gls-example.rds"
Rscript --vanilla GLS-paper/run_application.R --action=run --profile=smoke --cores=1 --input="$HOME/gls-example.rds" --output="$HOME/gls-example-fit"
Rscript --vanilla GLS-paper/run_application.R --action=report --output="$HOME/gls-example-fit"
```

Open `predictions.csv` for the observed counts, mean intensities and 95% count
intervals from the continuous and DSS fits. `DSS_selection.csv` contains the
multipliers, and `MCMC_diagnostics.csv` contains the chain diagnostics.
`application_results.rds` holds the fit index, selections, predictions and
provenance. You can also inspect the example input directly in R.

```r
source("GLS-paper/data/generate_example_data.R")
prepared <- generate_gls_example_data()
str(prepared, max.level = 1)
```

**Supply your own observations.** Save a named list as an RDS file. Each
column of `Y` must correspond to the same directed link in the graph.

| Field | Contents |
| --- | --- |
| `Y` | Time-by-link matrix of finite, nonnegative integer counts. |
| `graph` | List with `edges`, adjacency `A` and weights `W` in the same link order as `Y`. |
| `covariates` | Finite matrix of known predictors, one row per time point, including validation and test. |
| `split` | Lists of integer row indices named `train`, `validation` and `test`. Use consecutive, adjacent windows and at least three training rows. |
| Optional | `pre_history` for counts preceding `Y`, `pairs` for the candidate relationships, `means` for positive prior centering means and `control` for named `gls_control()` overrides. |

With the data at `$HOME/data/prepared.rds`, inspect the effective settings
before starting a full fit. Input control settings override profile defaults.

```sh
Rscript --vanilla GLS-paper/run_application.R --action=plan --profile=full --cores=3 --input="$HOME/data/prepared.rds"
Rscript --vanilla GLS-paper/run_application.R --action=run --profile=full --cores=3 --input="$HOME/data/prepared.rds" --output="$HOME/gls-observed-fit"
Rscript --vanilla GLS-paper/run_application.R --action=report --output="$HOME/gls-observed-fit"
```

The general application uses the package's default DSS candidate search.
The earlier Divvy comparison used the expanded search described below.

## Divvy experiment archive

This historical analysis used three-hour counts on 1,427 projected directed links. The [current Divvy study](applications/divvy/study/README.md) uses 24 routes and includes its inputs in the checkout.
An expanded validation search selected 970 of 8,429 candidate relationships.
The run used three parallel chains with 4,000 iterations per chain, 3,200
warmup iterations, `thin = 1`, `fixed_tau = 0.02`,
`affinity_model = "graph_laplace"` and `interweave_steps = 0L`.

Reproducing that table requires the separate `divvy simulation` workspace and
the Simulation 1 benchmark sources. Within that workspace, the run is at
`results_local_projection/graph_laplace_tau002_sparse_reuse_n4000_b3200_thin1_c3_20261117_235025/`.

| Location in the external run | Contents |
| --- | --- |
| `run_manifest.json`, `provenance/` | Prepared input, checksums, package source archive, worktree patch and fitting script |
| `fit/settings.rds`, `fit/fit_index.rds`, `fit/draws/` | Controls, chain index and all 2,400 retained draws |
| `prediction_evaluation_20261118/`, `dss_three_way_20261118/` | Evaluation settings, expanded DSS search, selected relationships and test forecasts |
| `simulation1_benchmarks_20261119/` | PNAR, sa-PGSS and neural benchmark results, combined test metrics and paired comparisons |

The external workspace's `scripts/` directory contains the projection, DSS,
scoring and benchmark scripts. The [one-day DivvyBike example](../examples/DivvyBike/README.md)
illustrates how to prepare station trips.

## Single-worker benchmark on Linux and macOS

Use the same R calls on both systems. The package links its Cholesky
factorization and triangular solves to the LAPACK and BLAS libraries configured
for R. The default weighted Gram matrix uses the package's own serial loop.
Linux alone does not select OpenBLAS or change the algorithm.

From the repository root, with the package dependencies installed, run

```sh
Rscript GLS-paper/tools/benchmark-gls-cpu.R
```

The script prints R's library information and builds two temporary copies of
the checkout. It compares the default loop with BLAS `DSYRK` using the same
linear algebra libraries. Both use a single chain with common thread limits
set to one. Each row gives median wall time over three synthetic 60-iteration
fits at 240 time points, the default time divided by the DSYRK time, and the
largest absolute difference in saved static coefficients for the first pair.
Values above one in the speedup column favor DSYRK. The script also compares
a fixed-input Gaussian solve. These short fits measure speed, not convergence.
Different floating-point summation orders can lead to different MCMC paths.

Use a separate R environment to compare another BLAS provider. The benchmark
leaves installed packages, system libraries and study checkpoints untouched.
Keep the same build and libraries when resuming an existing run.

## Workers and saved draws

The historical grid uses the [launcher helpers](R/launcher_helpers.R) for
options, output paths, workers and provenance. The prepared-data launcher uses
the [application workflow](applications/run.R), which can also resume an
interrupted fit with its original input, output and controls. Both default to `--action=plan`,
`--profile=smoke`, `--cores=12` and `--chunk-size=100`. Use `smoke` or `quick`
to check the workflow and `full` for the study settings.

For a three-chain application, put `n_chains = 3L` and `parallel_chains = TRUE`
in the prepared input's `control` list and allow `--cores=3` on a machine with
three available physical cores. Application chains use fork workers on Unix or
socket workers on Windows. The application caps workers at the number of
chains, available physical cores and the requested core budget. The historical
grid runs serially on Windows or when the requested budget is below its planned
worker count. On a Linux server, this command gives each
worker one BLAS thread when run in the same terminal before launching the fit.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

Each chain writes chunks of retained samples under `draws/`. DSS, prediction
and diagnostics can load the full retained history and additional prediction
arrays into memory. When moving a run, copy the entire output directory so
the index can find the draws. Report mode also reads earlier fits with draws
stored inside the fit object.
