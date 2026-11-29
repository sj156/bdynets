# Study 3 — Upstream surges

Can an unexpected increase in a source count improve its target's next forecast? The first downstream forecast after onset measures the value of the upstream observation before the forecaster has seen the target's own response.

## Design and methods

Each full panel contains eight source–target pairs and eight unaffected series. Training, validation and testing use 600, 150 and 250 bins. Source surges recur in all conditions. Cross independent target-local surges (off or on) with transmission from the designated source (off or on). When transmission is on, a one-standard-deviation rise in the observed source log count multiplies the next target mean by 1.25. The same replicate ID links counts driven by common observation noise and source-event times across conditions.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study3-gls.R) | `gls` uses all 576 candidate lag pairs and learns the Graph-Laplace weight on the supplied network (`rho0=0.9`). `gls-own` uses the 24 own-history lags, which have equal affinity. Both learn the global shrinkage scale. |
| [Competitors](tools/study3-competitors.R) | `pnar` uses the supplied network average, `sa-pgss` fits each stream separately and tunes its discounts on validation, and `graph-wavenet` learns an adaptive graph for point forecasts. |

Four conditions × 50 replicate IDs give **200 panels** and 1,000 scheduled method jobs. The published univariate sa-PGSS filter and two additional transmission strengths are planned extensions. The [software requirements](README.md#linux-installation) include the Python and upstream model settings for Graph WaveNet.

## Run the study

Install the [paper environment](README.md#linux-installation) and run from the repository root. Each arm defaults to a plan. The commands below use the shared study directory `GLS-paper/results` for panels, fits and reports.

```sh
TOOLS=GLS-paper/tools
RESULTS="$PWD/GLS-paper/results"
Rscript "$TOOLS/study3-gls.R" --action=plan --profile=full
Rscript "$TOOLS/study3-competitors.R" --action=plan --profile=full

Rscript "$TOOLS/study3-gls.R" --action=data --profile=full --output="$RESULTS"
Rscript "$TOOLS/study3-gls.R" --action=run --profile=full --output="$RESULTS"
Rscript "$TOOLS/study3-competitors.R" --action=run --profile=full --output="$RESULTS"
Rscript "$TOOLS/study3-gls.R" --action=report --profile=full --output="$RESULTS"
```

Generate the panels once. Both fitting arms can run on machines that can read the generated data and write to the same result store. The full profile uses IDs 1–50. For a one-ID execution check, use `--profile=smoke` throughout and set `RESULTS="$PWD/GLS-paper/results/smoke"`. To inspect one condition, add `--scenario=local-on-transmit-on` to data generation and both fits. The report action collects the entire saved study.

Every profile uses four chains per GLS MCMC fit. Each active chain runs in its own R process. Up to four chains run concurrently, capped by the physical cores available. Pass `--cores=2` on the GLS run to run two chains at a time. The fitting drivers print progress by replicate.

If `GLS-paper/results` already contains three-chain fits and their panels, skip data generation. Set `RESULTS="$PWD/GLS-paper/results/four-chain"` and add `--data-root="$PWD/GLS-paper/results"` to both run commands and the report command to reuse the panels and keep the new fits separate.

To run a paired pilot at manuscript size, use the commands below from the repository root. The pilot uses an independent seed stream. Each GLS fit runs four chains of 5,000 iterations, including 4,000 warmup iterations and 1,000 retained draws per chain. The four conditions share the upstream observations, episode times and observation noise. With one replicate the contrasts are descriptive.

```sh
TOOLS=GLS-paper/tools
RESULTS="$PWD/GLS-paper/results/surge-pilot-001"
Rscript "$TOOLS/study3-gls.R" --action=data --profile=pilot --replicate=1 --output="$RESULTS"
Rscript "$TOOLS/study3-gls.R" --action=run --profile=pilot --replicate=1 --output="$RESULTS"
Rscript "$TOOLS/study3-competitors.R" --action=run --profile=pilot --replicate=1 --output="$RESULTS"
Rscript "$TOOLS/study3-gls.R" --action=report --profile=pilot --output="$RESULTS"
Rscript GLS-paper/experiments/03-surges/summarize.R "$RESULTS"
```

To resume an interrupted fit, repeat the same run command with the original output directory and sampler settings. The GLS driver resumes committed MCMC checkpoints by default. A completed method job is reused after its input and fit identities are checked. Use the same installed R and package environment on workers that share the result store.

## Manuscript-size pilot results

The archived pilot used three chains per GLS fit. Replicate 1 contributes 40 first-post-onset target counts across eight targets in each condition. With transmission on and independent local surges off, first-step MAE was 15.33 for own-history GLS, 7.43 for full GLS and 7.49 for its primary DSS fit. The corresponding improvements adjusted for transmission-off conditions were 7.84 and 7.76 counts. When the targets also had local surges, first-step MAE was 26.36 for own-history GLS, 26.71 for full GLS and 26.26 for DSS. The adjusted improvements were 1.05 and 0.11 counts.

Graph WaveNet had the lowest first-step MAE in both conditions with local target surges, scoring 9.73 with transmission off and 14.22 with transmission on. Full GLS had the lowest first-step MAE with transmission alone (7.43), and sa-PGSS had the lowest when both effects were off (7.16). [Pilot report](experiments/03-surges/reference/pilot-001/report.html) · [All timing windows](experiments/03-surges/reference/pilot-001/timing-mae.csv) · [Complete metric table](experiments/03-surges/reference/pilot-001/comparison.csv)

The validation-selected DSS recovered all eight designated directions in both transmission-on conditions and selected zero of the eight reverse directions. It also selected one other cross-link with local surges off and six with local surges on. None of the eight dynamic fits reached 400 effective draws for network RMS. Between-panel uncertainty cannot be estimated from this pilot. [Paired gains](experiments/03-surges/reference/pilot-001/paired-improvement.csv) · [Selection by direction](experiments/03-surges/reference/pilot-001/directional-selection.csv) · [Chain diagnostics](experiments/03-surges/reference/pilot-001/diagnostics.csv)

## Read the results

Open `$RESULTS/reports/03-surges.html` for the joint report. The [R Markdown source](reports/03-surges.Rmd) and [archived one-replicate HTML](reports/03-surges.html) are available in the repository. The default panel manifest under `$RESULTS/03-surges/panels.csv` identifies each panel by condition, replicate, seed and checksum. The following exports are under `$RESULTS/03-surges/`.

Start with downstream count MAE in the `first` window, one bin after each source onset. The report gives each method minus own-history GLS. A negative value for full GLS means that the source history improved that forecast. For the paper's primary contrast, compute own-history minus full GLS at transmission on and off within the same replicate, then take their difference separately for local surges on and off.

Inspect offsets 1–3 (`early`), 4–8 (`late`) and `quiet` periods to see how long any gain lasts. The event masks in `comparison.csv` also distinguish source-only and local-only events. `pairs-planted`, `pairs-reverse` and `pairs-unaffected` show whether selected directions agree with the generator. The number of eligible target–time cells can vary by window, and the independent sampling unit for paired uncertainty is the panel.

Check `jobs.csv` and `failures.csv` for incomplete fits. In `paired.csv`, read `paired_n`, `finite_n` and `nonfinite_n` with each difference and its Monte Carlo standard error. Retain split R-hat and effective-sample-size flags from the dynamic GLS fits' `diagnostics.csv` files when presenting comparisons. The default monitoring thresholds are split R-hat ≤ 1.01 and ESS ≥ 400. These diagnostics describe within-fit sampling accuracy. The paired standard error describes variability across independent replicates.
