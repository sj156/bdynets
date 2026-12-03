# Study 1 — Recovery of directed neighbors under graph error

- **Design.** Each of 50 replicates generates 50 periods at 20 sites. Ten downstream sites each draw two distinct upstream parents with coefficients +0.75 and −0.75. Every site has own-lag coefficient 0.20 on log-counts centered at log(81), with reference rate 80. The correct map and the map with 25% target edge displacement share the same counts. Periods 1–24 fit the models, 25–30 select tuning settings, and 31–50 evaluate rolling one-step forecasts.
- **Models.** One GLS fit produces continuous GLS and sparse GLSS. The seven competitors are pooled PNAR(1), target-specific PNAR(1) and PNAR(2), Poisson lasso, sa-PGSS, STGCN, and Graph WaveNet. The full schedule has 100 GLS jobs and 700 competitor jobs.
- **Neighbor recovery.** Compare directed precision and recall, recovery of removed links, and selection of inserted links. Own lags are excluded. GLS screens cross-site effects using their training-posterior RMS amplitude.
- **Forecasts.** Compare count MAE, count RMSE, mean negative log predictive probability, and 95% predictive interval coverage and width against pooled PNAR(1) on matched replicates.

## Run Study 1

From the repository root, run the commands below in order. The [experiment setup](setup-experiment.r) supplies the full profile and confirmatory seed (200426). Each command specifies the task, panel directory, results directory, and core budget.

```sh
# 1. Generate shared panels
Rscript GLS-paper/tools/study1-gls.R --action=data --data-root="$PWD/results/study1-signed80/panels" --output="$PWD/results/study1-signed80" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study1-gls.R --action=plan --data-root="$PWD/results/study1-signed80/panels" --output="$PWD/results/study1-signed80" --cores=12
Rscript GLS-paper/tools/study1-competitors.R --action=plan --data-root="$PWD/results/study1-signed80/panels" --output="$PWD/results/study1-signed80" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study1-gls.R --action=run --data-root="$PWD/results/study1-signed80/panels" --output="$PWD/results/study1-signed80" --cores=12
Rscript GLS-paper/tools/study1-competitors.R --action=run --data-root="$PWD/results/study1-signed80/panels" --output="$PWD/results/study1-signed80" --cores=40

# 4. Render the joint HTML report
Rscript GLS-paper/tools/study1-gls.R --action=report --data-root="$PWD/results/study1-signed80/panels" --output="$PWD/results/study1-signed80" --cores=1
```

- Planning generates missing panels. Running prints the current plan before fitting.
- For an EDA preview, run the report command immediately after generating panels.
- Adjust the core budgets to your allocation. Data generation and reporting use one process.

## Outputs and run options

- **Report.** Open `results/study1-signed80/reports/01-graph-error.html`. It shows count trajectories, zero frequencies, and map changes after generation. Completed fits add mixing diagnostics, neighbor recovery, and paired forecast comparisons. [Report source](reports/01-graph-error.Rmd)
- **Diagnostics.** Full GLS uses four chains of 17,000 iterations, including 2,000 warmup per chain. Inspect split R-hat and ESS alongside each chain’s discount frequencies. The monitoring thresholds are 1.01 and 400, respectively.
- **Progress and resume.** After rendering, inspect `jobs.csv` and `failures.csv` under `results/study1-signed80/01-graph-error/`. Repeat the same fit command to resume with the original panels, seed, and sampler settings.
- **Smoke run.** Choose a separate results directory and use `--profile=smoke` throughout.
- **Optional sensitivity.** Add `--scenario=T50-error25-strong` to data generation and fitting to double the neighbor coefficient magnitude from 0.75 to 1.50. Use the same seed and replicate IDs. Omit the scenario flag when rendering.
