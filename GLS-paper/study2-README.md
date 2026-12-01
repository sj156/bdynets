# Study 2 — Multi-panel protocol for the directed grid

The manuscript's directed-grid simulation has two subsections: a signal-strength forecast comparison and a distance-by-dynamics comparison. This guide describes the separate 50-replicate protocol for the second question. Its generator calibrates to specified RMS targets and its physical models learn a Graph-Laplace affinity weight. For the exact one-panel Graph-Laplace fits and external benchmarks, use the [two-subsection manuscript guide](experiments/directed-grid/README.md).

## Design and methods

A 24-link directed grid gives 576 ordered pairs. The 1,200 training bins are followed by 300 validation bins and 300 test bins. Each non-null panel has 24 self effects and 20 active cross-link effects. The moderate cells cross local or mixed-distance support with static or sinusoidal effects at signal 0.10. A seasonal null and a stronger mixed-dynamic cell at 0.20 complete the six conditions. Signal is the RMS combined lag contribution to log intensity.

Separate pilot draws calibrate signal. If the initial scale is unstable or misses its RMS target by over 2%, the generator brackets and bisects using the same pilot innovations. The scale is fixed before the evaluation counts are drawn. Each saved panel records its realized RMS.

| Driver | Fitted models |
| --- | --- |
| [GLS](tools/study2-gls.R) | `gls` fits dynamic coefficients with learned Graph-Laplace affinity. `gls-static` learns the same Graph-Laplace weight with constant coefficients. `gls-flat` is the dynamic constant-affinity comparator. |
| [Competitors](tools/study2-competitors.R) | Pooled PNAR, PNAR(1), PNAR(2), Poisson lasso, sa-PGSS, STGCN and Graph WaveNet, using the Study 1 implementations. |

Six conditions × 50 replicate IDs give **300 panels** and 3,000 scheduled method jobs. The manuscript's two intermediate mixed-dynamic signals, 0.05 and 0.15, are planned extensions.

## Run 50 replicates with separate fitting arms

The following commands are for a Linux terminal. Install R 4.1 or later and the
[C and C++17 build tools](REPLICATION.md#environment), then download the package
and paper scripts.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/sj156/bdynets.git
cd bdynets
git sparse-checkout set bdynets GLS-paper
Rscript --vanilla GLS-paper/setup_environment.R
```

For a downloaded ZIP, open its extracted repository root and run the setup
command. The root contains both `bdynets/` and `GLS-paper/`. Run every command
below from that root. Each terminal sets its own absolute `RESULTS` path.

### Generate shared panels once

The full profile uses replicate IDs 1–50 for each of the six conditions,
giving 300 panels. These panels supply 900 GLS method jobs and 2,100 competitor
jobs. The condition names are `seasonal-null`, `local-static`,
`local-dynamic`, `mixed-static`, `mixed-dynamic` and
`mixed-dynamic-strong`.

```sh
RESULTS="$PWD/GLS-paper/results/study2-50-graph-laplace"

Rscript GLS-paper/tools/study2-gls.R \
  --action=data --cores=12 --profile=full --replicate=1:50 \
  --output="$RESULTS"
```

### Run GLS

This arm fits dynamic Graph-Laplace GLS, static Graph-Laplace GLS and the
constant-affinity dynamic comparator. DSS and the tolerance summary are
computed from each dynamic posterior.

```sh
RESULTS="$PWD/GLS-paper/results/study2-50-graph-laplace"

Rscript GLS-paper/tools/study2-gls.R \
  --action=run --profile=full --replicate=1:50 \
  --method=gls,gls-static,gls-flat --cores=12 \
  --output="$RESULTS"
```

Each MCMC fit has four chains with 5,000 iterations per chain, including
4,000 warmup iterations and thinning 1. Each chain retains 1,000 draws.
Each invocation defaults to 12 cores, capped by the detected allocation.
With 12 available cores, GLS fits three panels concurrently with four chain
workers per panel. Each panel runs its selected methods in sequence. Panel
generation and the competitor arm can each process up to 12 panels concurrently.
Use `--cores=1` for a serial run. Divide the core budget between arms if
both run on the same machine. Use `--action=plan` on either fitting command
to inspect its schedule before starting.

The Graph-Laplace score is calculated on the undirected edge-incidence graph
of the 24 directed road links. With adjacency `A` and degree matrix `D`,
the precision is `I + D - 0.9 A`. Correlations from its inverse are
standardized over the candidate pairs. Both graph-informed fits learn
`chi` in `g = exp(chi * score)` with the package's Graph-Laplace prior.
Static coefficients and dynamic loadings use the same affinity construction.
The `gls-flat` ablation has affinity one. GLS estimates the global
shrinkage scale under the existing prior.

### Run competitors independently

After data generation finishes, this arm can run in another terminal on
the same saved panels. Use the same result directory so the report can
match panels across methods. STGCN and Graph WaveNet require [R torch and LibTorch](study1-README.md).
The command runs all seven methods. Use `--method=pnar1,pnar2`, for example,
to run a subset.

```sh
RESULTS="$PWD/GLS-paper/results/study2-50-graph-laplace"

Rscript GLS-paper/tools/study2-competitors.R \
  --action=run --profile=full --replicate=1:50 \
  --cores=12 --output="$RESULTS"
```

The arms save method-specific jobs and can be rerun independently.
When using different machines, provide the same frozen panels through
`--data-root` and a shared result store through `--output`.
Workers sharing results should use the same R and installed package environment.

### Render the joint report

After both arms finish, run the report once. It collects the full study,
so omit the replicate, scenario and method filters.

```sh
RESULTS="$PWD/GLS-paper/results/study2-50-graph-laplace"

Rscript GLS-paper/tools/study2-gls.R \
  --action=report --profile=full --output="$RESULTS"
```

Open `$RESULTS/reports/02-sparse-grid.html`. Rendering requires
`rmarkdown`, `knitr` and Pandoc, as described in the
[environment guide](README.md#check-the-paper-environment).

### Preview, subsets and recovery

Replace `--action=run` with `--action=plan` in either fit command to inspect
the selected conditions, methods and job count. To run one condition 50 times,
add `--scenario=mixed-dynamic` to data generation and both fitting commands.
For a short execution check, use `--profile=smoke --replicate=1` throughout
and a separate output directory.

Repeat the original run command with matching inputs, sampler settings and
software to resume committed GLS checkpoints or reuse completed jobs.
Each method has its own output directory. The Graph-Laplace commands above
use a fresh result directory because the former distance-affinity fits
have a different model identity.

## Read the results

Open `$RESULTS/reports/02-sparse-grid.html` for the joint report. The [R Markdown source](reports/02-sparse-grid.Rmd) and [archived one-replicate HTML](reports/02-sparse-grid.html) are available in the repository. The default panel manifest under `$RESULTS/02-sparse-grid/panels.csv` identifies each panel by condition, replicate, seed and checksum. The following exports are under `$RESULTS/02-sparse-grid/`.

The main structural outcome is training-period trajectory RMSE for cross-link coefficients. In `comparison.csv`, use `window=pairs-cross` and `metric=trajectory_rmse`. Within each support pattern, compute dynamic GLS minus static GLS on each replicate, then compare that difference under dynamic and static truth. Inspect `active_amplitude_bias` and recall alongside RMSE. All 552 cross-links enter the cross-link RMSE, including inactive ones.

The joint report also shows held-out deviance relative to Poisson lasso. `support-path.csv` relates the number of retained pairs to held-out deviance along the frozen validation path. Use the saved validation selection when reporting the chosen graph. The historical [single-realization grid](run_simulation.R) uses a different signal definition.

Check `jobs.csv` and `failures.csv` for incomplete fits. In `paired.csv`, read `paired_n`, `finite_n` and `nonfinite_n` with each difference and its Monte Carlo standard error. Retain split R-hat and effective-sample-size flags from the dynamic GLS fits' `diagnostics.csv` files when presenting comparisons. The default monitoring thresholds are split R-hat ≤ 1.01 and ESS ≥ 400. These diagnostics describe within-fit sampling accuracy. The paired standard error describes variability across independent replicates.
