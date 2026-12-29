# Study 3 — Upstream surges

In this workflow `--model=adaptive` selects **Pooled GLS**, the simplified working model.

Can an unexpected increase in a source count improve its target's next forecast? The first downstream forecast after onset measures the value of the upstream observation before the forecaster has seen the target's own response.

## Publication comparison on the existing Linux bundle

For a fresh or interrupted Linux run use the [publication workflow](experiments/03-surges/publication/README.md). The results parent is the original `inputs` directory. The data action verifies 200 saved panels. Planning inventories the 400 Pooled GLS fits. Running finishes missing jobs and exports the results. Reporting rebuilds the export without fitting.

~~~sh
RESULTS="$PWD/inputs"
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=data --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=plan --results-dir="$RESULTS" --cores=56
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=run --results-dir="$RESULTS" --cores=56
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=report --results-dir="$RESULTS" --cores=1
~~~

The first downstream count after source onset is the primary forecast. Early and quiet periods provide context. The table gives own-history minus network MAE and the change in this gain when transmission is switched on, separately with and without local surges. Each SE uses matched differences across 50 replicate IDs. Review diagnostic warnings in the compact export before using the estimates.

The remaining sections cover the broader simulation with both priors and external competitors.

## Output layout

`--results-dir` takes the parent of the four study directories. For example, `--results-dir="$PWD/results"` writes `results/study3-upstream-surges/local-off-transmit-on/rep-001/data.rds`. Each of the four surge conditions contains its own replicate and method folders. Equal replicate IDs identify paired simulations across conditions. Reports are collected under `reports/`.

Repeat the original fit command to resume. Existing split-root runs accept their original paths and options. Keep draw-backed runs at their original absolute paths so their saved draw manifests can resolve the chunks. Use separate results roots for smoke and full runs.

## Design and methods

Each full panel contains eight source–target pairs and eight unaffected series. Training, validation and testing use 600, 150 and 250 bins. Source surges recur in all conditions. Cross independent target-local surges (off or on) with transmission from the designated source (off or on). When transmission is on, a one-standard-deviation rise in the observed source log count multiplies the next target mean by 1.25. The same replicate ID links counts driven by common observation noise and source-event times across conditions.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study3-gls.R) | `gls` uses all 576 candidate lag pairs and learns the Graph-Laplace weight on the supplied network (`rho0=0.9`). `gls-own` uses the 24 own-history lags, which have equal affinity. Each dictionary is fitted with vanilla GLS and Pooled GLS. Every fit yields continuous GLS and the validation-selected sparse projection GLSS. The surge panels have no calendar covariates. |
| [Competitors](tools/study3-competitors.R) | `pnar` uses the supplied network average, `sa-pgss` fits each stream separately and tunes its discounts on validation, and `graph-wavenet` learns an adaptive graph for point forecasts. |

Four conditions × 50 replicate IDs give **200 panels** and 1,400 scheduled method jobs. Additional transmission strengths remain planned extensions. Current competitors use R, including the shared native R torch implementation of Graph WaveNet.

## Run Study 3

Use the [paper environment](README.md#linux-installation) and run from the
repository root. Install the package and native neural libraries once:

~~~sh
Rscript GLS-paper/setup_environment.R --neural
~~~

Run the following commands in the same terminal. Adjust each core budget to your allocation.

~~~sh
RESULTS="$PWD/results"

# 1. Generate shared data
Rscript GLS-paper/tools/study3-gls.R --action=data --results-dir="$RESULTS" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study3-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study3-competitors.R --action=plan --results-dir="$RESULTS" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study3-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study3-competitors.R --action=run --results-dir="$RESULTS" --cores=40

# 4. Render the joint HTML report
Rscript GLS-paper/tools/study3-gls.R --action=report --results-dir="$RESULTS" --cores=1
~~~

Planning only prints the schedule. To inspect an existing run, set `RESULTS` to its original absolute results parent and repeat the plan commands.
Both groups use fixed-seed inputs and may run on machines sharing the result
store. A fresh output directory is needed when replacing historical Python
Graph WaveNet fits with R torch fits; their software identities are distinct.

The full profile keeps the existing design: **50 replicates × four conditions =
200 panels**, with **800 GLS fits** (400 per prior) and **600 competitor fits**. Each GLS fit
has **four chains, 15,000 iterations, 5,000 warm-up and thin=1**: 10,000
retained draws per chain and 40,000 per fit. With 12
available cores, GLS processes up to three panels with four chain workers each;
the competitor driver processes up to 12 panels with one compute worker each. Methods
within a panel run sequentially. BLAS, OpenMP and torch use one thread per
compute worker. Budgets are per command: divide the available cores between
commands if running both groups on the same machine.

Add `--replicate=1` or `--scenario=local-off-transmit-on` to generation and
fitting for a selected panel. Ranges and lists are accepted, for example
`--replicate=1:5` or `--replicate=1,3`. The default core cap is four.
Use `--profile=smoke` throughout, with fresh data/output roots, for a small
workflow check. Smoke uses four chains of 16 iterations with eight warm-up.

On a fresh results root the default GLS commands run and compare both priors. Use `--model=vanilla` or `--model=adaptive` for one prior, or `--method=gls` for the full dictionary alone. The shared core budget applies to one prior at a time. Pooled GLS checkpoints and draws are under `$RESULTS/adaptive/study3-upstream-surges`. Its `reports/` folder gives the raw panel scores and matched differences between Pooled GLS and vanilla GLS for each GLS and GLSS specification. The joint HTML includes these comparisons.

For frozen inputs in the earlier `03-surges` layout, pass `--data-root=/absolute/path/to/data-parent --output=/absolute/path/to/results-parent` to plan, run and report. Use the same profile and seed as the input manifest. The full design contains 200 panels. The four manuscript pilot panels use a different seed stream. Raw retained-draw arrays for the full four-way comparison require about 437 GiB before compression and filesystem overhead (200 panels, two priors and two dictionaries).

For a results parent with the original `study3/study3-comparison.dcf` marker, `--action=data` verifies all 200 frozen panels. The default run adds both lag dictionaries for Pooled GLS. Use `--model=vanilla` or `--model=both` only if those additional fits are intended.

Repeat the same run command to resume committed MCMC checkpoints or reuse
completed verified jobs. Settings, seeds, frozen inputs, code identities and
scored artifacts are checked before reuse. The report collects the saved
study; omit scenario, replicate and method selectors from its command.
Use a fresh output root for this longer-chain configuration; old shorter-chain
fits and checkpoints are not interchangeable with it.

The entry scripts remain short. Shared planning and parallel queues live in
[panel-schedule.R](experiments/panel-schedule.R); data generation and fit records
remain in [fit-workflow.R](experiments/fit-workflow.R). The
[Study 3 neural adapter](experiments/study3-benchmarks.R) reuses Study 1's R torch
architectures and training without adding predictive intervals to point forecasts.

## Read the results

Open `$RESULTS/study3-upstream-surges/reports/03-surges.html` for the joint report. The [R Markdown source](reports/03-surges.Rmd) and [archived one-replicate HTML](reports/archive/03-surges.html) are available in the repository. The default panel manifest under `$RESULTS/study3-upstream-surges/panels.csv` identifies each panel by condition, replicate, seed and checksum. The following exports are under `$RESULTS/study3-upstream-surges/reports/`.

Start with downstream count MAE in the `first` window, one bin after each source onset. The report gives each method minus own-history GLS. A negative value for full GLS means that the source history improved that forecast. For the paper's primary contrast, compute own-history minus full GLS at transmission on and off within the same replicate, then take their difference separately for local surges on and off.

Inspect offsets 1–3 (`early`), 4–8 (`late`) and `quiet` periods to see how long any gain lasts. The event masks in `comparison.csv` also distinguish source-only and local-only events. `pairs-planted`, `pairs-reverse` and `pairs-unaffected` show whether selected directions agree with the generator. The number of eligible target–time cells can vary by window, and the independent sampling unit for paired uncertainty is the panel.

Check `jobs.csv` and `failures.csv` for incomplete fits. In `paired.csv`, read `paired_n`, `finite_n` and `nonfinite_n` with each difference and its Monte Carlo standard error. Retain split R-hat and effective-sample-size flags from the dynamic GLS fits' `diagnostics.csv` files when presenting comparisons. The default monitoring thresholds are split R-hat ≤ 1.01 and ESS ≥ 400. These diagnostics describe within-fit sampling accuracy. The paired standard error describes variability across independent replicates.

## Historical reference

The [archived four-panel report](experiments/03-surges/reference/pilot-001/report.html) and [diagnostics](experiments/03-surges/reference/pilot-001/diagnostics.csv) document an earlier three-chain pilot. Its scores are separate from the 50-replicate publication comparison.
