# Study 4 · Recovery after a sign reversal

Can full-edge GLS recover interactions that reverse sign? How many edges can GLSS remove while preserving the reversal and one-step forecast accuracy? The formal design uses 50 independent panels at each of four strengths (0.15, 0.20, 0.25 and 0.30), for 200 panels. The pilot archive contains the first panel at each strength. An explicit upper bound of up to 100 replicates per strength is supported.

## Pilot results

Full-edge GLS retains all 870 directed cross-series edges and 30 self-lags. On the four archived panels, GLSS retained all 58 true cross-series edges and estimated their signs correctly in both regimes. It also retained 40 to 429 inactive cross-series edges. Self-lags are counted separately below. [Edge recovery figure](reference/pilot-001/figures/GLS-sign-reversal-pilot.pdf) · [Structural scores](reference/pilot-001/evaluation/structure.csv)

| Strength (ρ) | GLSS cross-series edges | GLSS self-lags | GLS MAE | GLSS MAE | GLS Poisson deviance | GLSS Poisson deviance |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.15 | 98 | 3 | 1.0546 | 1.0538 | 1.1762 | 1.1761 |
| 0.20 | 146 | 5 | 1.1273 | 1.1245 | 1.1761 | 1.1742 |
| 0.25 | 212 | 9 | 1.3379 | 1.3307 | 1.3385 | 1.3254 |
| 0.30 | 487 | 17 | 1.7383 | 1.7267 | 1.4237 | 1.4030 |

Across the seven forecasting methods, GLSS had the lowest pilot Poisson deviance at all four strengths and the lowest MAE at the first three. Graph WaveNet had the lowest MAE at ρ = 0.30 (1.6533). Chain mixing was weakest at that strength for `network_RMS` (split R-hat 1.269, ESS 27). The pilot has one panel per strength, so it cannot estimate variation across independent panels at a given strength. [All seven forecasts](reference/pilot-001/paper-evaluation/forecasts.csv) · [Chain diagnostics](reference/pilot-001/evaluation/diagnostics.csv)

The pilot forecast figure compares each method with full-edge GLS at the same test time. Points and bars give the median and interquartile range of 75 loss ratios. A ratio below one favors the comparison method. Each strength has its own axis range. [Pilot forecast figure](reference/pilot-001/figures/GLS-sign-reversal-forecasts.pdf) · [Time-level scores](reference/pilot-001/paper-evaluation/by-time.csv)

## Design and methods

We use Setting (a) from Wang et al. The generator produces 450 responses for 30 series with log intercept 0.5 and lagged counts capped at six. Only the first two series drive responses. Their effects alternate between +ρ and −ρ across targets and reverse together at response 151. The true network has 58 cross-series effects and two self-lags. The supplied graph gives all cross-series pairs the same prior weight. Every method uses the same frozen data within each strength and replicate. [Wang et al., *Detecting Abrupt Changes in High-Dimensional Self-Exciting Poisson Processes*](https://doi.org/10.5705/ss.202021.0221) · [Data generator](generate.R)

- **GLS and GLSS.** One rank-one dynamic GLS fit learns the Graph-Laplace weight and global shrinkage scale. Each of three chains runs for 5,000 iterations with 4,000 warmup iterations and `thin=1`. Full GLS keeps all 900 lag effects. GLSS uses 600 posterior draws to construct a path of sparse projections. It selects the smallest support whose excess validation deviance over the best candidate lies within one paired standard error, estimated with circular blocks of eight time points. Each selected edge keeps a single nonnegative multiplier across both regimes. [Fitting](fit_gls.R) · [DSS selection and scoring](score_gls.R)
- **Forecast benchmarks.** Poisson lasso uses capped lags and a validation-selected penalty. The target-specific log-linear PNAR(1) and PNAR(2) fits use the target's own lag and the average lag across the other series. Series-wise sa-PGSS tunes its discount dynamics on validation. Graph WaveNet uses 12 observed lags and chooses its checkpoint by validation MAE. All seven methods forecast the same 75 test times after 300 training and 75 validation times. Each panel score averages count MAE or Poisson deviance over 2,250 time–series observations. [Forecast scoring](score_paper_forecasts.R)
- **Change-point benchmark.** Penalized dynamic programming (PDP) uses the released `changepoints` 1.1.0 segment criterion with λ = 0.03, γ = 0.10 and minimum segment parameter 90. Its 300-observation training fit supplies the structural comparison. Its 450-observation retrospective fit estimates the break location. [PDP implementation and checks](pdp_benchmark.R) · [Pilot change-point results](reference/pilot-001/evaluation/changepoints.csv)

## Linux setup

Use an R development installation with C, C++17, Fortran, GNU Make and Cairo PDF support. Use Python 3.11 or 3.12 with `venv` and `pip` for the CPU commands below. If you already have this checkout, start in the directory containing `GLS-paper/` and skip the download.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/sj156/bdynets.git
cd bdynets
git sparse-checkout set bdynets GLS-paper
```

The setup helper installs this checkout, its R dependencies and the glmnet 5.2 version used by PDP. The last command checks the installed R environment. For an existing installation, use the check directly and rerun setup if it reports a missing or incompatible package.

```sh
Rscript --vanilla GLS-paper/setup_environment.R --sign-reversal
Rscript --vanilla GLS-paper/setup_environment.R --sign-reversal --check
```

Use a virtual environment for Graph WaveNet. A Python environment already containing compatible NumPy and PyTorch can run the driver directly. Its active Python interpreter runs the benchmark.

```sh
python3 -m venv "$HOME/.venvs/bdynets-sign-reversal"
. "$HOME/.venvs/bdynets-sign-reversal/bin/activate"
python3 -m pip install "numpy==2.3.5"
python3 -m pip install --index-url https://download.pytorch.org/whl/cpu "torch==2.8.0"
```

First-time data generation and benchmarking fetch checksum-verified sources for the Wang et al. generator, the PDP build and the upstream Graph WaveNet model. With a local copy of the pinned Graph WaveNet `model.py`, set `BDYNETS_GWNET_MODEL` to its path. The archived Graph WaveNet run used PyTorch 2.8.0 with CUDA 12.8 and NumPy 2.3.5. CPU runs can give different scores. To use a GPU, install CUDA-enabled PyTorch and pass `--device cuda`. [Pinned Graph WaveNet source](https://github.com/nnzhan/Graph-WaveNet/blob/6b162e80c59a1d494809252eca055cff93dc66b1/model.py)

## Run from the repository root

Print the formal plan using Python alone. The default range is 1–50, for 200 panels, 600 GLS chains and 1,400 panel-by-method forecast scores. To run a single replicate, pass `--first 1 --last 1`.

```sh
STUDY=GLS-paper/experiments/04-sign-reversal
OUT=results/sign-reversal
python3 "$STUDY/run_study.py" plan --parallel-reps 3 --jobs 1
```

For a new run, the following command fits and scores all 50 replicates, including the structural PDP benchmark. The example uses three concurrent replicates and one strength at a time within each replicate, for at most nine simultaneous GLS chains. Use `--parallel-reps 1` for a three-chain budget.

```sh
python3 "$STUDY/run_study.py" all --output "$OUT" --parallel-reps 3 --jobs 1 --device cpu
```

**Continuing after 20 completed replicates.** Set `OUT` to the existing directory containing `rep-001/` through `rep-020/`. This adds 30 replicates (120 panels and 360 chains). Use the same fitting code, R packages and Graph WaveNet device as in the first 20. The example below uses CUDA. Graph WaveNet runs one replicate at a time on the shared device. The last command reads results for all 50 replicates.

```sh
python3 "$STUDY/run_study.py" all --output "$OUT" --first 21 --last 50 \
  --parallel-reps 3 --jobs 1 --device cuda
python3 "$STUDY/run_study.py" summary --output "$OUT" --first 1 --last 50
```

For a staged 50-replicate run, use the same output directory and bounds in each command. The shell function below includes the shared options. `score` requires results from both fitting stages. `summary` reads completed panel scores and does not refit models.

```sh
study4() {
  python3 GLS-paper/experiments/04-sign-reversal/run_study.py "$1" \
    --output "$OUT" --first 1 --last 50 --jobs 2 --device cpu
}
study4 data
study4 gls
study4 benchmarks
study4 score
study4 summary
```

## Outputs and figures

To reproduce the manuscript's structural recovery table for full GLS and GLSS
from all 50 completed replicates, run the following from the repository root.
The CSV gives means and sample standard deviations in percent for each strength
and across all 200 panels. Self-lags are excluded.

```sh
Rscript --vanilla GLS-paper/experiments/04-sign-reversal/plot_structure_replicates.R \
  "$OUT" 1 50 "$OUT/summary/rep-001-050/structural-recovery.csv"
```

- Each replicate directory such as `results/sign-reversal/rep-001/` contains `panels.csv`, the four `rho-NNN/` directories and `paper-evaluation/forecasts.csv`. Each strength directory holds the frozen panel, truth, model outputs and fit logs.
- The formal forecast summary is written to `$OUT/summary/rep-001-050/`. It contains `panel-scores.csv` with one row per replicate, strength and method, and `distribution.csv` with group sizes, means, standard deviations, Monte Carlo standard errors and quartiles. Two figures show the raw test MAE and Poisson deviance across independent panels, with a separate scale for each strength and metric. `forecast-boxplots.pdf` labels the methods beside horizontal boxes. `forecast-boxplots-by-method.pdf` uses vertical boxes and a shared color legend in the same left-to-right order as the seven methods in each panel. A single replicate appears as a point. [Summary script](summarize_replicates.R)
- The archive includes the four frozen pilot panels and compact scoring inputs. Redraw both pilot figures and summarize the archived scores with the following commands. These commands need R and skip model fitting.

```sh
STUDY=GLS-paper/experiments/04-sign-reversal
PILOT="$STUDY/reference/pilot-001"
FIGS=results/sign-reversal/pilot-figures
mkdir -p "$FIGS"
Rscript --vanilla "$STUDY/plot_paper_pilot.R" "$PILOT" "$FIGS/GLS-sign-reversal-pilot.pdf"
Rscript --vanilla "$STUDY/plot_forecast_benchmarks.R" "$PILOT/paper-evaluation/by-time.csv" "$FIGS/GLS-sign-reversal-forecasts.pdf"
Rscript --vanilla "$STUDY/summarize_replicates.R" "$PILOT" 1 1 results/sign-reversal/summary/rep-001-001
```
