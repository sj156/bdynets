# GLS for dynamic count networks

The GLS functions in `bdynets` model how earlier counts on one directed link
help predict later counts on another. The continuous GLS fit estimates these
relationships. Its sparse summary (GLSS) uses decoupled shrinkage and selection
(DSS) on a validation window to select relationships for forecasting.

## Install from GitHub

<a id="linux-installation"></a>

Use R 4.1 or later and the [C and C++17 build tools](REPLICATION.md#environment).
These terminal commands download the package and paper scripts, skip the large
datasets for other studies, and install `bdynets` in your R user library.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/sj156/bdynets.git
cd bdynets
git sparse-checkout set bdynets GLS-paper
Rscript --vanilla GLS-paper/setup_environment.R
```

If you downloaded the [full repository ZIP](https://github.com/sj156/bdynets/archive/refs/heads/main.zip),
unpack it, open a terminal in the directory containing `GLS-paper/`, and run
just the last command. Then load the package in R.

```r
library(bdynets)
```

## Try GLS in R

Fit a short chain example on eight directed links, inspect the relationships selected on validation, and compare continuous GLS and sparse GLSS on held-out counts.

```r
demo <- gls_run_multihop_example("smoke", side = 2L)
print(demo$fit)
demo$fit$pairs[demo$dss$selected, c("source", "target", "pair"), drop = FALSE]
demo$scores[, c("Model", "MAECount", "Coverage95")]
```

The smoke run checks execution. Use longer chains and inspect convergence for inference.

## Check the paper environment

From the [downloaded checkout](#install-from-github), check that R can load
the installed package, its compiled numerical code and the interfaces the
paper scripts use.

```sh
Rscript --vanilla GLS-paper/setup_environment.R --check
```

Rendering the case reports requires the R packages `rmarkdown` and `knitr` and
an installation of Pandoc. All four studies use native R torch for their neural comparators. Install with
`Rscript GLS-paper/setup_environment.R --neural`; add `--directed-grid` for Study 2
or `--sign-reversal` for Study 4.
For legacy application drivers using the historical Python adapter, point
`BDYNETS_PYTHON` to a Python environment with NumPy and PyTorch. For offline
use, set `BDYNETS_GWNET_MODEL` to the checksum-verified
[upstream model.py](https://github.com/nnzhan/Graph-WaveNet/blob/6b162e80c59a1d494809252eca055cff93dc66b1/model.py).

## Studies and applications

The study guides give full-run commands. The linked reports include smoke runs and single-panel pilots.

| Case | Scientific question | Walkthrough | Rendered example |
| --- | --- | --- | --- |
| [1. Error in the supplied graph](study1-README.md) | How does forecast or recovery loss change when a known fraction of true PNAR edges is rewired? | [Rmd](reports/01-graph-error.Rmd) | [HTML](reports/01-graph-error.html) |
| [2. Directed grid, two manuscript subsections](experiments/directed-grid/README.md) | How does signal strength affect forecasting, and how do distance and time variation affect recovery? | [10-replicate GLS and benchmark arms](study2-README.md) · [Archived protocol Rmd](reports/02-sparse-grid.Rmd) | [Archived protocol smoke report](reports/02-sparse-grid.html) |
| [3. Upstream surges](study3-README.md) | Does the first observation of an upstream event improve the next downstream forecast when propagation is present? | [Rmd](reports/03-surges.Rmd) | [Full-size paired pilot](experiments/03-surges/reference/pilot-001/report.html) · [Smoke report](reports/03-surges.html) |
| [4. Sign reversal](study4-README.md) | Can GLS recover a reversal and retain predictive accuracy after edge selection? | [Separate R drivers](study4-README.md#run-the-study) | [Forecasts](experiments/04-sign-reversal/reference/pilot-001/figures/GLS-sign-reversal-forecasts.pdf) · [Edge recovery](experiments/04-sign-reversal/reference/pilot-001/figures/GLS-sign-reversal-pilot.pdf) |
| Divvy | Forecast departures on six training-selected origin–destination links during the bundled Chicago day | [Rmd](reports/divvy.Rmd) | [HTML](reports/divvy.html) |
| PeMS | Forecast five-minute flow at four adjacent US-101 northbound stations during the bundled California day | [Rmd](reports/pems.Rmd) | [HTML](reports/pems.html) |

For Study 2, the [unified run guide](study2-README.md) runs manuscript Sections 5.1 and 5.2 with independent GLS and benchmark arms, shared frozen panels and parallel replicate workers. All four studies have separate GLS and competitor R entry points. Plan prints tasks and CPU allocation; run executes. Studies 1 and 3 generate shared panels before fitting. Study 4 also has an optional data-only step and its own report entry point. See the [driver options and output files](experiments/README.md).

## Run the applications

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

## Replication details

<a id="directed-grid-simulation"></a>
<a id="prepared-data-application"></a>
<a id="divvy-experiment-archive"></a>

- [Directed-grid manuscript runs](experiments/directed-grid/README.md)
- [Fit GLS to your own count panel](REPLICATION.md#prepared-data-application)
- [Reproduce the archived Divvy result](REPLICATION.md#divvy-experiment-archive)
- [Configure workers, checkpoints and saved draws](REPLICATION.md#workers-and-saved-draws)
