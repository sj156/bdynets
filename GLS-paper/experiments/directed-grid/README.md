# Directed-grid simulation

The manuscript uses a bidirectional 3 × 3 road grid to answer two questions. Both subsections have 24 directed road segments, 576 candidate lag relationships and chronological windows of 1,200 / 300 / 300. Each test forecast uses the counts observed through the preceding time point.

| Manuscript subsection | What varies | What to compare |
| --- | --- | --- |
| [Signal strength and predictive benchmarking](#signal-strength-and-predictive-benchmarking) | At signals 0, 0.10 and 0.15, the rank-one generating factor follows the covariance-discount model. The nonzero cases have 24 self effects and 20 cross-links at mixed distances. | Compare held-out forecasts from GLS, its DSS projection (GLSS), PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet. |
| [Propagation distance and coefficient dynamics](#propagation-distance-and-coefficient-dynamics) | At signal 0.10, cross one-hop or mixed-distance sources with static or smoothly varying coefficients. Include a seasonal null and a mixed-dynamic reference at 0.15. | At a fixed physical prior compare static and dynamic GLS. At fixed dynamics compare Graph-Laplace and constant affinity. Assess prediction, coefficient trajectories, amplitude and support by distance. [Paired-panel guide](paired-panel/README.md) |

The paired panel uses a sinusoidal truth generated independently of the fitted discount model. It uses the same noise stream across conditions and calibrates their lag contributions on independent pilot draws. Each subsection has its own simulated data and decision rule. Estimate the effect of changing a model component by comparing fits on the same panel within a subsection.

## Run 50 parallel replicates of manuscript Section 5

From the repository root, use R with its C/C++ toolchain and a Python 3.9+ benchmark environment. The following Linux/macOS example schedules three replicates at once within a nine-core budget. Each replicate runs the two subsections in sequence. Each GLS fit uses three chains of 5,000 iterations, discards the first 4,000 of each chain and keeps the last 1,000 with thinning 1.

```sh
GRID=GLS-paper/experiments/directed-grid
OUT="$HOME/gls-section5-q015-r50"
Rscript --vanilla GLS-paper/setup_environment.R --directed-grid
python3 -m venv "$HOME/.venvs/gls-grid"
. "$HOME/.venvs/gls-grid/bin/activate"
python -m pip install -r "$GRID/benchmarks/requirements.txt"
python "$GRID/run_replicates.py" plan --workers 3 --cores 9
python "$GRID/run_replicates.py" run --output "$OUT" --workers 3 --cores 9 --unstable redraw
```

The default range is 1 through 50 in **each** subsection. Run `--study signal` or `--study paired` for a single subsection, or use `--first 1 --last 2` to run two formal replicates. Add `--device cuda` for CUDA-enabled PyTorch. The driver limits concurrent neural stages to one on a shared GPU. By default it runs up to two replicates at a time. It caps each at three compute workers and reduces concurrency to fit the available CPU budget. The signal-strength R launcher runs its three chains sequentially on Windows and supports simultaneous independent replicates there. The paired-panel launcher can distribute its chains across Windows or Unix workers.

| Subsection | One replicate | Seeds |
| --- | --- | --- |
| Signal strength (`signal`) | Three signals × seven methods. The methods use the same saved data within each signal. | `20261011 + 100003 * (replicate - 1)` |
| Distance and dynamics (`paired`) | Six conditions × nine methods. All six conditions share innovations within a replicate. The ten independent calibration pilots are fixed across replicates. | `20261130 + 100003 * (replicate - 1)` |

The table gives the first candidate seed for each replicate. For signal-strength replicate 1, the first two candidates (20261011 and 25261161) hit the intensity guard. Candidate 30261311 generates all three full-length panels and is also the single-run full-profile default. The quick profile uses 25261161. The paired experiment uses 20261130 for replicate 1. Data generation and GLS sampling vary by replicate. Neural training and sa-PGSS retain their original algorithm seeds.

Each job writes its settings, generation attempts, logs and results under `rep-001/signal/` or `rep-001/paired/`, and so on. Use a fresh root for the 0.15 design. Rerun the same command and output path to resume. Completed stages are reused. An interrupted paired fit reuses completed chains. An interrupted signal-strength fitting stage keeps its partial directory for inspection and restarts that fit. Keep the output directory in place because on-disk posterior draws are referenced by path.

The driver generates every condition in a replicate before fitting. Both generators reject nonfinite intensities or rates above 100,000. In a first-attempt check of the 50 signal-study seeds, 8 hit the guard at 0.15 and 40 generated all three signals. The fit summary therefore describes panels on which the generator completes. The `--unstable redraw` option replaces the entire rejected replicate within that subsection, adding `50 * 100003` to its seed per attempt. The `--unstable record` option retains the original 50 seed assignments, reports rejected replicates separately and scores the ones that generated all conditions. The driver also records infeasible paired supports, and stops if a fitting or software error occurs. Specify one policy for an entire batch and use a separate output path for a different policy.

The driver checks every requested condition and method before creating the tables. To rebuild the full summary from completed runs:

```sh
python "$GRID/run_replicates.py" summary --output "$OUT"
```

Open `summaries/rep-001-050/`. Each table has a `*_by_replicate.csv` with the individual observations and a `*_summary.csv` with their mean, sample SD and Monte Carlo standard error (SD divided by the square root of the number of defined replicates).

| Table prefix | Contents |
| --- | --- |
| `signal_generation.csv`, `paired_generation.csv` | All attempted seeds by replicate, in order, with accepted and rejected draws. Per-attempt logs identify the generator error. |
| `signal_forecast`, `paired_forecast` | Test Poisson deviance, count MAE and intensity RMSE for all methods. The signal study uses the forecast mean or point for MAE. The paired study uses predictive count medians when available and the native point forecast for the neural models. |
| `paired_fitted` | Forecast scores and retained support size for continuous GLS, both DSS rules and validation-selected lasso. |
| `paired_recovery` | Support, sign, amplitude and trajectory recovery by generating condition, method, selection rule and pair group. `n_defined` identifies how many replicates contribute to each metric, including the null condition where several metrics are undefined. |

## Signal strength and predictive benchmarking

From the repository root, [install the paper environment](../../README.md#install-from-github). Run the primary study to generate the panels and fit GLS, GLSS and the two PNAR orders. The full profile uses three chains of 5,000 iterations with 4,000 warmup iterations each. The DSS rule chooses the smallest support within 0.7% of continuous GLS validation deviance.

```sh
GRID=GLS-paper/experiments/directed-grid
RESULTS="$HOME/gls-grid-signal-strength"
Rscript --vanilla "$GRID/signal-strength/run.R" --action=plan --profile=full --cores=3
Rscript --vanilla "$GRID/signal-strength/run.R" --action=run --profile=full --cores=3 --output="$RESULTS"
```

The remaining three comparisons use the saved counts, calendar, graph and split under `$RESULTS/benchmark_data/`. Install the [benchmark dependencies](benchmarks/README.md) and run the following in the same terminal.

```sh
Rscript --vanilla "$GRID/benchmarks/run_sa_pgss.R" --result-dir="$RESULTS"
python "$GRID/benchmarks/run_deep_benchmarks.py" --result-dir "$RESULTS" --device cpu
Rscript --vanilla "$GRID/benchmarks/combine_benchmark_results.R" --result-dir="$RESULTS"
```

Open `$RESULTS/tables/all_benchmark_performance.csv` for metrics from the new run. The [archived forecast table](signal-strength/paper-scores.csv) reports the earlier panel at signals 0, 0.10 and 0.20. For a short execution check use `--profile=smoke` in both R launcher commands and a new output directory. Pass `--smoke --signals=0.10` to sa-PGSS and `--quick --signals 0.10` to the neural script.

## Propagation distance and coefficient dynamics

The paired-panel guide gives the six conditions, scripts, and checked results. The physical fits learn the Graph-Laplace weight and global shrinkage scale. The primary DSS rule uses one paired standard error on validation. The 0.7% rule from the first subsection supplies the sensitivity analysis. The signal-strength subsection uses a different physical prior. [Paired-panel guide](paired-panel/README.md)

The following commands use the stored one-panel summaries to redraw results or generate and fit a new copy of the formal paired panel. Use a fresh output directory for the fit.

```sh
GRID=GLS-paper/experiments/directed-grid
Rscript --vanilla "$GRID/paired-panel/run.R" report "$HOME/gls-grid-paired-report"
Rscript --vanilla GLS-paper/setup_environment.R --directed-grid
Rscript --vanilla "$GRID/paired-panel/run.R" full "$HOME/gls-grid-paired"
python "$GRID/paired-panel/run_benchmarks.py" "$HOME/gls-grid-paired"
```

Use the [Python benchmark environment](benchmarks/README.md) for the last command. It compares all five external methods on the same six frozen panels and saves the joint comparison in `evaluation/benchmark_comparison.csv`. The archived comparison used 0.20 for the stronger mixed-dynamic condition and 7,200 held-out counts per condition. [Archived comparison](paired-panel/reference/benchmark_comparison.csv) · [Neural training records](paired-panel/reference/neural-training.csv) · [sa-PGSS validation choices](paired-panel/reference/sa-pgss-selection.csv)

The separate [protocol Study 2 guide](../../study2-README.md) documents its RMS-target generator, distance-based shrinkage and two study arms. Use the Section 5 commands above to repeat the two manuscript designs.
