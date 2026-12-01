# Directed-grid simulation

The manuscript uses a bidirectional 3 × 3 road grid to answer two questions. Both subsections have 24 directed road segments, 576 candidate lag relationships and chronological windows of 1,200 / 300 / 300. Each test forecast uses the counts observed through the preceding time point.

| Manuscript subsection | What varies | What to compare |
| --- | --- | --- |
| [Signal strength and predictive benchmarking](#signal-strength-and-predictive-benchmarking) | At signals 0, 0.10 and 0.15, the rank-one generating factor follows the covariance-discount model. The nonzero cases have 24 self effects and 20 cross-links at mixed distances. | Compare held-out forecasts from GLS, its DSS projection (GLSS), PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet. |
| [Propagation distance and coefficient dynamics](#propagation-distance-and-coefficient-dynamics) | At each of signals 0.10 and 0.15, cross one-hop or mixed-distance sources with static or smoothly varying coefficients, giving eight conditions. | At a fixed physical prior compare static and dynamic GLS. At fixed dynamics compare Graph-Laplace and constant affinity. Assess prediction, coefficient trajectories, amplitude and support by distance. [Paired-panel guide](paired-panel/README.md) |

The paired panel uses a sinusoidal truth generated independently of the fitted discount model. It uses the same noise stream across conditions and calibrates their lag contributions on independent pilot draws. Each subsection has its own simulated data and decision rule. Estimate the effect of changing a model component by comparing fits on the same panel within a subsection.

## Run 10 parallel replicates of manuscript Section 5

[Study 2](../../study2-README.md) is the common run guide for both subsections.
It gives installation and one-time data generation, separate `--arm gls`
and `--arm benchmarks` commands, worker/core budgets, recovery and joint summaries.
The [Python driver](run_replicates.py) defaults to both subsections and replicate
IDs 1–10. The R tools `study2-gls.R` and `study2-competitors.R` delegate to
that same driver.

The current Section 5.1 signals are 0, 0.10 and 0.15. The archived
single-panel table used 0, 0.10 and 0.20. Section 5.2 now uses the full
four-cell distance-by-dynamics design at both 0.10 and 0.15.

Each replicate uses the paper generators and chronological windows below.
The physical GLS fits use learned Graph-Laplace affinity. Both arms consume the
same saved input and checksums. Inputs and scientific settings are checked before
completed stages are reused. Store batch outputs outside the checkout.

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

The paired-panel guide gives the eight current conditions and archived six-condition results. The physical fits learn the Graph-Laplace weight and global shrinkage scale. The primary DSS rule uses one paired standard error on validation. The 0.7% rule from the first subsection supplies the sensitivity analysis. The unified replicated workflow also uses learned Graph-Laplace affinity for the signal-strength GLS fit. [Paired-panel guide](paired-panel/README.md)

The following commands use the stored one-panel summaries to redraw results or generate and fit a new copy of the formal paired panel. Use a fresh output directory for the fit.

```sh
GRID=GLS-paper/experiments/directed-grid
Rscript --vanilla "$GRID/paired-panel/run.R" report "$HOME/gls-grid-paired-report"
Rscript --vanilla GLS-paper/setup_environment.R --directed-grid
Rscript --vanilla "$GRID/paired-panel/run.R" full "$HOME/gls-grid-paired"
python "$GRID/paired-panel/run_benchmarks.py" "$HOME/gls-grid-paired"
```

Use the [Python benchmark environment](benchmarks/README.md) for the last command. It compares all five external methods on the same eight frozen panels and saves the joint comparison in `evaluation/benchmark_comparison.csv`. The archived comparison used 0.20 for the stronger mixed-dynamic condition and 7,200 held-out counts per condition. [Archived comparison](paired-panel/reference/benchmark_comparison.csv) · [Neural training records](paired-panel/reference/neural-training.csv) · [sa-PGSS validation choices](paired-panel/reference/sa-pgss-selection.csv)

The [Study 2 guide](../../study2-README.md) uses these manuscript generators and separates GLS from benchmarks for both subsections. Historical RMS-target protocol outputs are archived under their original identities.
