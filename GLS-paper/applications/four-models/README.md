# GLS launcher setup

The `four-models` folder contains the data, launchers and bdynets 0.3.0.9023 source. Use a terminal on macOS or Linux. The launcher builds a private copy of the package in each output folder. If you use both ZIPs, extract them into the same parent folder so the links between guides work.

## Step 1. Choose a study

| Launcher guide | Default run | Free space |
| --- | --- | ---: |
| [Divvy bike trips](DIVVY.md) | Four GLS models and 28 benchmark jobs | 29 GiB |
| [PeMS freeway traffic](PEMS.md) | Four GLS models | 89 GiB |
| [Chicago burglaries](CHICAGO-NB.md) | Two negative binomial models | 82 GiB |

The estimates include a 12 GiB reserve. For Chicago Poisson, use the [separate launcher and setup](../chicago-workstations/README.md).

## Step 2. Install the software

From the repository root, run the command below. If you extracted the ZIP, open its `four-models` folder instead. Stay in this folder for the remaining steps.

```sh
cd GLS-paper/applications/four-models
```

### R packages

Use R 4.1 or later, `make` and a C++17 compiler. Install the required packages once.

```sh
Rscript --vanilla -e 'install.packages(c("posterior", "BayesLogit", "digest",
  "filelock", "curl", "data.table", "ggplot2", "jsonlite", "magrittr", "Rcpp",
  "matrixStats"), repos = "https://cloud.r-project.org")'
```

### Python for neural benchmarks

The default Divvy run includes neural benchmarks. You can skip Python for the default PeMS and Chicago negative binomial runs.

If you already have NumPy 1.24 or later and PyTorch 2.1 or later, set `BDYNETS_PYTHON` to the full path of that Python interpreter. Otherwise, create an environment once.

```sh
python3 -m venv "$HOME/.venvs/bdynets-gls"
export BDYNETS_PYTHON="$HOME/.venvs/bdynets-gls/bin/python"
"$BDYNETS_PYTHON" -m pip install -r neural/requirements.txt
```

Repeat the `export` line in each new terminal.

## Step 3. Check and run your study

Choose the commands for [Divvy](DIVVY.md#step-2-check-the-plan), [PeMS](PEMS.md#step-2-check-the-plan) or [Chicago](CHICAGO-NB.md#step-2-check-the-plan). Check the plan before starting a fit.

Each full Bayesian model uses **eight chains**. On 16 available cores the launcher can sample two models at once. Set `export MC_CORES=8` before the preview to limit the whole run to eight workers. The `--cores` option limits workers per model.

[Sampling and disk estimates](REFERENCE.md#sampling-and-scheduling) · [Optional software checks](REFERENCE.md#verification) · [Restarts and results](REFERENCE.md#recovery-and-results)
