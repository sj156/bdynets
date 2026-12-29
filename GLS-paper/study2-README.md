# Study 2 — Directed-grid forecasting and relationship recovery

In this workflow `--model=adaptive` selects **Pooled GLS**, the simplified working model.

## Four-fit demonstration

Start with [one simulated network](experiments/study2-pilot/demo.md) and four fits.
With the current package installed, run the following from the repository root.

~~~sh
RESULTS="$PWD/results"
Rscript --vanilla GLS-paper/tools/study2-demo.R --action=run --results-dir="$RESULTS" --cores=4
~~~

This produces the coefficient figure and a small score table.

## Six-model comparison

The [overlap experiment](experiments/study2-pilot/README.md) separates the effects of graph information, shared shrinkage and dynamics. Its 240 fits use 40 panels. The `study2-pilot.R` driver also supports smoke tests, checkpoint recovery and the existing multi-machine workflow.

## Directed-grid replication study

How do signal strength, propagation distance and changing coefficients affect GLS?
Sections 5.1 and 5.2 use a bidirectional 3 × 3 road grid: 24 directed segments,
576 ordered lag pairs and chronological windows of 720 training, 180 validation
and 900 rolling one-step test observations (rows 901–1,800). The default is **10 independent paired replicates per condition**.

Section 5.1 uses signals **0, 0.10 and 0.15**. Section 5.2 crosses physical or
mixed-distance support with static or dynamic coefficients at **both 0.10 and 0.15**:
eight conditions. Each non-null panel has 24 self effects and 20 cross effects.
Within each strength, the four cells share a template and innovations; ten
independent pilot panels calibrate their RMS contributions before evaluation.

## Output layout

`--results-dir` takes the parent of the four study directories. For example, `--results-dir="$PWD/results"` writes `results/study2-directed-grid/paired-010-physical-static/rep-001/data.rds`. Each condition has its own dataset and method folders. The three signal conditions and eight paired conditions sit at the same level. The alternative DSS loss adds `-poisson-deviance` to GLS method directories and writes its tables under `reports/poisson-deviance/`. It reuses the same datasets and competitor fits. The `workers/` directory holds replicate-level generation records, job status and logs. Reports are collected under `reports/`.

Repeat the original fit command to resume. Existing split-root runs accept their original paths and options. Keep draw-backed runs at their original absolute paths so their saved draw manifests can resolve the chunks. Use separate results roots for smoke and full runs.

For the full paired GLS run, use `Rscript GLS-paper/tools/resume-study2.R plan --results-dir="$PWD/results"` to inspect progress. Replace `plan` with `run` to continue pending replicates. The helper also recognizes a parent containing the original `study2-gls/` and `study2-data/` directories. The external-drive invocation still accepts `STUDY2_ROOT`.

## Run Study 2

Use the [paper environment](README.md#install-from-github) and run from the
repository root. Install lasso and native R neural dependencies once:

~~~sh
Rscript GLS-paper/setup_environment.R --directed-grid --neural
~~~

Run the following commands in the same terminal. Adjust each core budget to your allocation.

~~~sh
RESULTS="$PWD/results"

# 1. Generate shared data
Rscript GLS-paper/tools/study2-gls.R --action=data --results-dir="$RESULTS" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study2-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study2-competitors.R --action=plan --results-dir="$RESULTS" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study2-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study2-competitors.R --action=run --results-dir="$RESULTS" --cores=40

# 4. Build the joint report
Rscript GLS-paper/tools/study2-gls.R --action=report --results-dir="$RESULTS" --cores=1
~~~

Planning only prints the workload. Both fitting commands create or
reuse the same fixed-seed inputs and can run on separate machines with the same
R/package environment. New runs write under `study2-directed-grid/` in the selected results root.

- **GLS** uses learned Graph-Laplace affinity at rho = 0.9 and learned global
  shrinkage. Section 5.1 reports continuous GLS and its GLSS projection from
  the same fit. Section 5.2 fits static physical, dynamic physical and dynamic
  constant-affinity GLS. Constant affinity remains the explicit comparator.
  Full fits use four chains, 15,000 iterations, 5,000 warm-up and `thin=1`,
  retaining 10,000 draws per chain.
- **Competitors** fits pooled PNAR, PNAR(1), PNAR(2), sa-PGSS, STGCN, Graph WaveNet
  and validation-tuned Poisson lasso in both subsections. Select the added
  methods individually with `--method=pooled-pnar` or `--method=lasso`.
  Both neural methods use the package trainer and the same zero floor for
  Poisson rates as the general rolling comparison.

For 10 replicates, plan prints **110 condition panels**, **270 vanilla GLS fits and 270 Pooled GLS fits** and
**770 competitor fits**. Each GLSS decision reuses its corresponding GLS fit. Each group has
20 scheduling tasks, one replicate and subsection per task. With the budgets
above, GLS runs up to three tasks with four chain workers each. The competitor
driver can run all 20 tasks with one worker each. Methods within each task run
sequentially. BLAS, OpenMP and torch use one thread per compute worker. Parent
processes coordinate and can add small transient overhead. Budgets apply to
each command independently: give each six cores when sharing 12 cores.

Add `--replicate=1` or `--study=signal` / `--study=paired` to either script
for a smaller selection. Replicate ranges and lists are accepted, for example
`--replicate=1:10` or `--replicate=1,3`. Use `--workers=2` to cap simultaneous
tasks. Competitors also accepts `--method=pnar1,pnar2` for a selected check;
a complete joint report requires every method.

For a small Section 5.1 execution check, add `--profile=smoke --study=signal`
to each step and use a separate results root. Smoke is not an
inferential run. Section 5.1 smoke uses one chain with 14 iterations and 7 warm-up
iterations. Section 5.2 smoke keeps all eight full-size inputs but uses three
chains with 40 iterations and 20 warm-up iterations.

## Resume or generate inputs separately

Repeat the same run command to reuse completed, verified method fits.
Saved chain results are retained. An unfinished chain restarts from its seed,
with its incomplete draw directory preserved separately. Settings, runtime
identities, input hashes and result hashes are checked before reuse. Changed
settings require a new output root. Source and package updates also require
a new data root under the native driver's frozen-input identity checks; the
fixed-seed scientific design remains unchanged. Do not mix previous Python-driver result
directories with the new native R records.

The data-only action needs no neural installation. You can skip it when fitting from scratch.

Unstable panels follow a deterministic reserved redraw sequence. Attempts and
accepted seeds are recorded in the generation metadata and exported by the report. Only recognized simulation-instability
errors trigger redraws. Use `--unstable=record` consistently to record unstable
replicates without replacement. Installation, fitting and I/O failures stop.

## Read the results

Run the report step after both groups finish to collect matching replicates.
Open `study2-directed-grid/reports/` under the same results root. Use the same study, profile and replicate selection as the fit.

| Output | Contents |
| --- | --- |
| `jobs.csv`, `failures.csv`, `generation.csv` | Completion, failures and generation attempts. Incomplete studies stop before publishing averages. |
| `forecast_by_replicate.csv`, `forecast_summary.csv` | Five count forecast metrics. Replicate mean, SD and MCSE. |
| `paired_by_replicate.csv`, `paired_summary.csv` | Method-minus-GLS in 5.1; method-minus-dynamic-physical-GLS in 5.2. Negative differences favor the named method for errors and log loss. Compare coverage to 0.95 and width at similar coverage. |
| `recovery_by_replicate.csv`, `recovery_summary.csv` | Section 5.2 relationship and trajectory recovery. |
| `path_by_replicate.csv`, `chain_jaccard_by_replicate.csv`, `chains_by_replicate.csv`, `diagnostics_by_replicate.csv` | Validation paths, support agreement, chain estimates, split Rhat and ESS. |

Both subsections use paired one-standard-error selection. Section 5.2 also retains continuous and 0.7% sensitivity scores
in each fit's scores.csv. All five metrics use the same rolling one-step test link counts, including zeros.
Count MAE and count RMSE score the reported mean or neural point forecast.
Coverage is the fraction inside the inclusive 2.5% and 97.5% predictive count
quantiles; width is their mean difference in counts. Mean negative log predictive
probability scores the marginal count mass in nats. GLS and GLSS use negative binomial mixtures with sampled sizes. The sa-PGSS model uses its own predictive mixture. PNAR, lasso and both neural methods use plug-in Poisson
rates. A zero mass gives infinite loss.
Replicate MCSE
measures between-panel variation; retain within-fit MCMC diagnostics separately.

## Code layout

| File | Role |
| --- | --- |
| `tools/study2-gls.R`, `tools/study2-competitors.R` | Public R entry points. |
| `tools/study2-report.R` | Compatibility alias for the GLS report action. |
| `experiments/study2/cli.R`, `schedule.R` | Options, plan printing and bounded process scheduling. |
| `experiments/study2/data.R`, `io.R` | Inputs, seeds, locks and durable records. |
| `experiments/study2/gls.R`, `signal-fit.R` | GLS fitters and parallel chain workers. |
| `experiments/study2/competitors.R`, `report.R` | Native R benchmarks and paired summaries. |
| `experiments/directed-grid/signal-strength/`, `paired-panel/scripts/` | Scientific data generators, samplers and scoring. |

The [manuscript design guide](experiments/directed-grid/README.md) describes both
subsections. Historical one-panel tables retain their original signal values,
sampling budgets and provenance and are distinct from this ten-replicate design.
They are not results from the current four-chain, 15,000-iteration runs.



Both subsections use the package split and forecast scoring helpers. DSS constructs
candidate projections from training posterior draws. In Section 5.2 each candidate
is evaluated only over validation rows, using the chosen validation loss for the
one-standard-error selection. After selection, each distinct retained support
gets a rolling test pass conditioned on validation history.

The default DSS loss is mean negative log predictive probability. At each validation
link and time, average the Poisson probability of the observed count over projected
posterior intensity draws before taking its negative logarithm. Average across
links and compare each candidate to the minimum using paired validation-time
differences with circular blocks of eight (shortened for small validation sets).
For selection by Poisson deviance at the predictive mean, pass
`--dss-loss=poisson_deviance` to the GLS and report commands. The default is
`--dss-loss=mean_neg_log_prob`. The two comparisons share frozen data and competitor forecasts.

## GLS family

The standard GLS command fits vanilla GLS and Pooled GLS to the same frozen panels. Both use the study’s four Fourier covariates. Pooled GLS shrinks the intercepts toward an estimated common level and estimates a separate slope for each series under a common normal distribution for each Fourier term. Each posterior supplies continuous GLS and its validation-selected GLSS forecast. The signal study adds 30 Pooled GLS fits. The paired grid adds 240 Pooled GLS fits across the static physical, dynamic physical and dynamic constant-affinity specifications. The static fit uses its rank-zero network prior with the same pooled intercept and hierarchical calendar priors.

On the MCMC volume the standard command recognizes the historical split-root layout and verifies the archived vanilla fits and scores before fitting pending Pooled GLS models.

~~~sh
Rscript GLS-paper/tools/study2-gls.R --action=run --results-dir=/Volumes/MCMC/GLS --cores=12
Rscript GLS-paper/tools/study2-gls.R --action=report --results-dir=/Volumes/MCMC/GLS --cores=1
~~~

The `gls-family/` report contains the forecasts for both decisions and both models plus paired differences between Pooled GLS and vanilla GLS. In the split layout it is written under `study2-gls/mean_neg_log_prob/`. The report action also collects the existing competitor and recovery summaries when complete. Use `--model=vanilla` or `--model=adaptive` for one model. Reinstall this checkout before the first Pooled GLS run.
