# Study 1 — Recovery of directed neighbors under graph error

- **Design.** Each of 50 replicates generates 100 periods at 20 sites. The correct map and the map with 25% target edge displacement share the same counts. Periods 1–40 fit the models, 41–50 select tuning settings, and 51–100 evaluate rolling one-step forecasts.
- **Models.** One GLS fit produces continuous GLS and sparse GLSS. The seven competitors are pooled PNAR(1), target-specific PNAR(1) and PNAR(2), Poisson lasso, sa-PGSS, STGCN, and Graph WaveNet. The full schedule has 100 GLS jobs and 700 competitor jobs.
- **Neighbor recovery.** Compare directed precision and recall, recovery of removed links, and selection of inserted links. Own lags are excluded. GLS screens cross-site effects using their training-posterior RMS amplitude.
- **Forecasts.** Compare count MAE, count RMSE, mean negative log predictive probability, and 95% predictive interval coverage and width against pooled PNAR(1) on matched replicates.

## Run from the repository root

Set up R, the local package, and LibTorch once per fitting machine. See the [installation guide](README.md#linux-installation) for system dependencies.

```sh
Rscript GLS-paper/setup_environment.R --neural
```

Run these commands from the repository root. Each driver generates missing panels and prints its plan before fitting. Both arms use the same output directory and seed.

```sh
RESULTS="$PWD/GLS-paper/results/study1-100periods-200426"

Rscript GLS-paper/tools/study1-gls.R --action=run --seed=200426 --output="$RESULTS" --cores=12
Rscript GLS-paper/tools/study1-competitors.R --action=run --seed=200426 --output="$RESULTS" --cores=40
Rscript GLS-paper/tools/study1-gls.R --action=report --seed=200426 --output="$RESULTS"
```

- The default profile runs all 50 replicates. Adjust the core counts to your allocation.
- To inspect the EDA before fitting, run the first command with `--action=plan`, then run the report command. Continue with the three commands above.

## Outputs and run options

- **Report.** Open `$RESULTS/reports/01-graph-error.html`. It shows count trajectories, zero frequencies, and map changes after generation. Completed fits add mixing diagnostics, neighbor recovery, and paired forecast comparisons. [Report source](reports/01-graph-error.Rmd)
- **Diagnostics.** Full GLS uses four chains of 17,000 iterations, including 2,000 warmup per chain. Inspect split R-hat and ESS alongside each chain’s discount frequencies. The monitoring thresholds are 1.01 and 400, respectively.
- **Progress and resume.** After rendering, inspect `jobs.csv` and `failures.csv` under `$RESULTS/01-graph-error/`. Repeat the same fit command to resume with the original panels, seed, and sampler settings.
- **Smoke run.** Choose a separate results directory and use `--profile=smoke` throughout.
- **Optional sensitivity.** Add `--scenario=T100-error25-strong` to data generation and fitting to double the neighbor coefficient from 0.30 to 0.60. Use the same seed and replicate IDs. Omit the scenario flag when rendering.
