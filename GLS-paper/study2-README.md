# Study 2 — Multi-panel protocol for the directed grid

The manuscript's directed-grid simulation has two subsections: a signal-strength forecast comparison and a distance-by-dynamics comparison. This guide describes the separate 50-replicate protocol for the second question. Its generator calibrates to specified RMS targets and its physical models use distance weights. For the exact one-panel Graph-Laplace fits and external benchmarks, use the [two-subsection manuscript guide](experiments/directed-grid/README.md).

## Design and methods

A 24-link directed grid gives 576 ordered pairs. The 1,200 training bins are followed by 300 validation bins and 300 test bins. Each non-null panel has 24 self effects and 20 active cross-link effects. The moderate cells cross local or mixed-distance support with static or sinusoidal effects at signal 0.10. A seasonal null and a stronger mixed-dynamic cell at 0.20 complete the six conditions. Signal is the RMS combined lag contribution to log intensity.

Separate pilot draws calibrate signal. If the initial scale is unstable or misses its RMS target by over 2%, the generator brackets and bisects using the same pilot innovations. The scale is fixed before the evaluation counts are drawn. Each saved panel records its realized RMS.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study2-gls.R) | `gls` fits dynamic coefficients with distance-based shrinkage. `gls-static` uses constant coefficients with the same distance weights, and `gls-flat` fits the dynamic model with constant affinity across pairs. |
| [Competitors](tools/study2-competitors.R) | `poisson-lasso` applies an absolute-value penalty to lag coefficients, leaves the calendar and intercept unpenalized, and tunes the penalty on validation. |

Six conditions × 50 replicate IDs give **300 panels** and 1,200 scheduled method jobs. The manuscript's two intermediate mixed-dynamic signals, 0.05 and 0.15, are planned extensions.

## Run the study

Install the [paper environment](README.md#linux-installation) and run from the repository root. Each arm defaults to a plan. The commands below use the shared study directory `GLS-paper/results` for panels, fits and reports.

```sh
TOOLS=GLS-paper/tools
RESULTS="$PWD/GLS-paper/results"
Rscript "$TOOLS/study2-gls.R" --action=plan --profile=full
Rscript "$TOOLS/study2-competitors.R" --action=plan --profile=full

Rscript "$TOOLS/study2-gls.R" --action=data --profile=full --output="$RESULTS"
Rscript "$TOOLS/study2-gls.R" --action=run --profile=full --output="$RESULTS"
Rscript "$TOOLS/study2-competitors.R" --action=run --profile=full --output="$RESULTS"
Rscript "$TOOLS/study2-gls.R" --action=report --profile=full --output="$RESULTS"
```

Generate the panels once. Both fitting arms can run on machines that can read the generated data and write to the same result store. The full profile uses IDs 1–50. For a one-ID execution check, use `--profile=smoke` throughout and set `RESULTS="$PWD/GLS-paper/results/smoke"`. To inspect one condition, add `--scenario=mixed-dynamic` to data generation and both fits. The report action collects the entire saved study.

Every profile uses four chains per GLS MCMC fit. Each active chain runs in its own R process. Up to four chains run concurrently, capped by the physical cores available. Pass `--cores=2` on the GLS run to run two chains at a time. The fitting drivers print progress by replicate.

If `GLS-paper/results` already contains three-chain fits and their panels, skip data generation. Set `RESULTS="$PWD/GLS-paper/results/four-chain"` and add `--data-root="$PWD/GLS-paper/results"` to both run commands and the report command to reuse the panels and keep the new fits separate.

To resume an interrupted fit, repeat the same run command with the original output directory and sampler settings. The GLS driver resumes committed MCMC checkpoints by default. A completed method job is reused after its input and fit identities are checked. Use the same installed R and package environment on workers that share the result store.

## Read the results

Open `$RESULTS/reports/02-sparse-grid.html` for the joint report. The [R Markdown source](reports/02-sparse-grid.Rmd) and [archived one-replicate HTML](reports/02-sparse-grid.html) are available in the repository. The default panel manifest under `$RESULTS/02-sparse-grid/panels.csv` identifies each panel by condition, replicate, seed and checksum. The following exports are under `$RESULTS/02-sparse-grid/`.

The main structural outcome is training-period trajectory RMSE for cross-link coefficients. In `comparison.csv`, use `window=pairs-cross` and `metric=trajectory_rmse`. Within each support pattern, compute dynamic GLS minus static GLS on each replicate, then compare that difference under dynamic and static truth. Inspect `active_amplitude_bias` and recall alongside RMSE. All 552 cross-links enter the cross-link RMSE, including inactive ones.

The joint report also shows held-out deviance relative to Poisson lasso. `support-path.csv` relates the number of retained pairs to held-out deviance along the frozen validation path. Use the saved validation selection when reporting the chosen graph. The historical [single-realization grid](run_simulation.R) uses a different signal definition.

Check `jobs.csv` and `failures.csv` for incomplete fits. In `paired.csv`, read `paired_n`, `finite_n` and `nonfinite_n` with each difference and its Monte Carlo standard error. Retain split R-hat and effective-sample-size flags from the dynamic GLS fits' `diagnostics.csv` files when presenting comparisons. The default monitoring thresholds are split R-hat ≤ 1.01 and ESS ≥ 400. These diagnostics describe within-fit sampling accuracy. The paired standard error describes variability across independent replicates.
