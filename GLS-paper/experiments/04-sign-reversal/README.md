# Study 4 · Recovery after a sign reversal

For the focused 100-fit comparison of common and mixed reversals, see the [publication workflow](publication/README.md).

Can full-edge GLS recover interactions that reverse sign? How many edges can GLSS remove while preserving the reversal and one-step forecast accuracy? The formal design uses 50 independent panels at each of four strengths (0.15, 0.20, 0.25 and 0.30), for 200 panels. The pilot archive contains the first panel at each strength. An explicit upper bound of up to 100 replicates per strength is supported.

## Design and methods

We use Setting (a) from Wang et al. The generator produces 450 responses for 30 series with log intercept 0.5 and lagged counts capped at six. Only the first two series drive responses. Their effects alternate between +ρ and −ρ across targets and reverse together at response 151. The true network has 58 cross-series effects and two self-lags. The supplied graph gives all cross-series pairs the same prior weight. Every method uses the same frozen data within each strength and replicate. [Wang et al., *Detecting Abrupt Changes in High-Dimensional Self-Exciting Poisson Processes*](https://doi.org/10.5705/ss.202021.0221) · [Data generator](generate.R)

- **GLS and GLSS.** One rank-one dynamic GLS fit learns the Graph-Laplace weight and global shrinkage scale. Each of four chains runs for 15,000 iterations with 5,000 warmup iterations and `thin=1`, retaining 10,000 draws per chain and 40,000 per fit. Full GLS keeps all 900 lag effects. GLSS uses 600 posterior draws to construct a path of sparse projections. It selects the smallest support whose excess validation deviance over the best candidate lies within one paired standard error, estimated with circular blocks of eight time points. Each selected edge keeps a single nonnegative multiplier across both regimes. [Fitting](fit_gls.R) · [DSS selection and scoring](score_gls.R)
- **Forecast benchmarks.** Poisson lasso uses capped lags and a validation-selected penalty. The target-specific log-linear PNAR(1) and PNAR(2) fits use the target's own lag and the average lag across the other series. Series-wise sa-PGSS tunes its discount dynamics on validation. Graph WaveNet uses 12 observed lags and chooses its checkpoint by validation MAE. All seven methods forecast the same 75 test times after 300 training and 75 validation times. Each panel score averages count MAE or Poisson deviance over 2,250 time–series observations. [Forecast scoring](score_paper_forecasts.R)
- **Change-point benchmark.** Penalized dynamic programming (PDP) uses the released `changepoints` 1.1.0 segment criterion with λ = 0.03, γ = 0.10 and minimum segment parameter 90. Its 300-observation training fit supplies the structural comparison. Its 450-observation retrospective fit estimates the break location. [PDP implementation and checks](pdp_benchmark.R) · [Pilot change-point results](reference/pilot-001/evaluation/changepoints.csv)

## Run Study 4

Follow the [Study 4 run guide](../../study4-README.md) and install dependencies
once from the repository root.

~~~sh
Rscript GLS-paper/setup_environment.R --sign-reversal --neural
~~~

Run the following commands in the same terminal.

~~~sh
RESULTS="$PWD/results"

# 1. Generate shared data
Rscript GLS-paper/tools/study4-gls.R --action=data --results-dir="$RESULTS" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study4-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study4-competitors.R --action=plan --results-dir="$RESULTS" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study4-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study4-competitors.R --action=run --results-dir="$RESULTS" --cores=40

# 4. Build the joint report
Rscript GLS-paper/tools/study4-gls.R --action=report --results-dir="$RESULTS" --cores=1
~~~

Both groups use fixed-seed inputs and
different method directories in the same result store. The full guide covers
shared data/output roots, core allocation, selected replicates, interrupted
runs and summaries. All current orchestration and neural training use R;
the PDP solver remains native C++.

## Read the results

For default 50-replicate runs, read panel-level scores, uncertainty summaries,
forecast figures and structural-recovery tables under
`$RESULTS/study4-sign-reversal/reports/rep-001-050/`. Each fit retains its paths and
chain diagnostics. Use matching data/output and replicate options for custom runs.
The report checks for missing fits before publishing averages.

## Four-metric forecast report

The four-metric forecast report uses count MAE, count RMSE, 90% predictive
interval coverage and mean 90% interval width. Scores include all 2,250
test counts in each panel, including zeros. GLS and GLSS use the 5th and
95th quantiles of their posterior negative binomial mixtures. sa-PGSS uses empirical
count quantiles from its predictive particles. PNAR and Poisson lasso use
their fitted Poisson distributions. Graph WaveNet contributes MAE and RMSE,
with unavailable interval metrics left blank.

To obtain this report from completed fits, set `OUT` to the directory
containing `rep-001/` through `rep-050/` and run from the repository root.
The last numeric argument controls concurrent panel replays. Each replay
uses one CPU thread.

~~~sh
STUDY=GLS-paper/experiments/04-sign-reversal
Rscript --vanilla "$STUDY/run_four_metrics.R" "$OUT" 1 50 8
~~~

The replay uses stored posterior draws, selected DSS decisions and sa-PGSS
settings. It verifies agreement with the archived forecast means and
sa-PGSS 95% intervals before reporting 90% intervals. Use the fitting
package version and grid forecast scripts associated with the stored
results. An optional fifth argument supplies that grid-script directory.
Completed panel reports can be reused when the inputs and scoring code
match.

Outputs are written under `$OUT/four-metrics-90/`. The
`summary/rep-001-050/` directory contains per-panel scores, means and
standard deviations, an MAE/RMSE boxplot figure and a four-metric LaTeX table.
The R entry point was also checked by replaying the first replicate with
two workers.

## Historical reference

The [first-replicate archive](reference/pilot-001/README.md) contains the original panels, scores and figures. Keep its counts, truth, random-number streams and manifest for the publication workflow. The archived three-chain estimates are separate from the new four-chain comparison.
