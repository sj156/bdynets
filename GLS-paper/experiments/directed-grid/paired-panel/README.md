# Recovery of signed, time-varying network relationships

This directory generates a paired panel across eight conditions, using seed
20261130. Each panel has 24 directed road segments, 576 candidate lag pairs
and consecutive windows of 720 training, 180 validation and 900 rolling test times.
The archived fits used 0.20 for the strong mixed-dynamic condition. The
current design has the complete four-cell distance-by-dynamics design at both
0.10 and 0.15. The existing six-condition archive is retained. The [archived core comparison](reference/primary_comparison.csv) contains 24 fits.
The [benchmark comparison](reference/benchmark_comparison.csv) includes the
five external competitors alongside the four core methods, giving 54
condition–method combinations.

## Render the recorded results

Run the following from the repository root with base R. It writes the tables
and three figures (PDF and PNG) to `output/archived/evaluation/` beside this
README. You may give an output directory as the final argument.

```sh
Rscript GLS-paper/experiments/directed-grid/paired-panel/run.R report
```

## Reproduce the fits

Use R 4.1 or later and a C and C++ toolchain compatible with R (Rtools on
Windows). The setup command installs this checkout and the Poisson lasso
dependency. The next command fits and scores the four core methods.

```sh
Rscript GLS-paper/setup_environment.R --directed-grid
Rscript GLS-paper/experiments/directed-grid/paired-panel/run.R full
```

The full run writes beneath `output/panel_001_q010_q015/`. The eight input objects and
the pilot-calibration table are generated before any fit. Methods run in
sequence, with four parallel chains per GLS fit. Each chain runs for
15,000 iterations, discards the first 5,000 and retains every subsequent
draw (`thin=1`), giving 10,000 retained draws per chain. Use a new run directory
when changing settings; keep it in place to resume completed chains on rerun.
Smoke fits retain three chains of 40 iterations with 20 warm-up iterations.
The archived results used three chains of 5,000 iterations with 4,000 warm-up
iterations, R 4.6.1, bdynets 0.2.1 and glmnet 5.2. They have not been rerun under
the current longer sampling budget. The current
generator checks all eight first-panel count matrices against the
[two-strength fingerprints](first-panel-signals.csv). The four 0.10 conditions
and the 0.15 mixed-dynamic condition retain the earlier design's counts.

For another forecasting method, generate the exact same inputs without
fitting the four models. A custom output path is shared by the data and
subsequent fits.

```sh
Rscript GLS-paper/experiments/directed-grid/paired-panel/run.R generate output/paired-grid
```

## Run the external benchmarks

Use the native R [Study 2 workflow](../../../study2-README.md) for matching GLS
and benchmarks, including the five external methods and Poisson lasso:

~~~sh
Rscript GLS-paper/tools/study2-gls.R --action=plan --study=paired --cores=12
Rscript GLS-paper/tools/study2-competitors.R --action=plan --study=paired --cores=12
~~~

Replace `plan` with `run` to execute ten replicates. Add `--replicate=1`
for the first paired panel. Both groups create or verify identical fixed-seed
inputs. The [benchmark guide](../benchmarks/README.md) describes native R models.

## Design and outputs

Each of the two strength groups, q = 0.10 and q = 0.15, crosses one-hop versus
mixed-distance support with static versus dynamic coefficients, giving eight
conditions. Each has 24 active self pairs
and 20 active cross pairs. Mixed support contains eight one-hop, eight two-hop
and four distant cross pairs. The same ten independent pilot designs calibrate the network contribution
across the four cells separately within each strength group. Each dynamic path is
bounded, smooth and independent of the fitted covariance-discount recursion.
The [Study 2 workflow](../../../study2-README.md) repeats these same generators
and defaults to ten replicates with separate GLS and benchmark arms.

The comparisons use validation-tuned all-pairs Poisson lasso, static
Graph-Laplace GLS, dynamic constant-affinity GLS and dynamic Graph-Laplace
GLS. Each GLS fit learns tau. Physical affinity uses shared road endpoints,
rho = 0.9 and one learned positive affinity coefficient. The primary DSS
summary uses a paired one-standard-error rule with circular blocks of eight
validation times. The default is mean negative log predictive probability, with Poisson deviance available as an alternative. A 0.7% validation-loss tolerance relative to continuous GLS gives
the sensitivity summary. Scoring uses 600 training draws for the DSS path,
150 for validation, and 600 for final rolling
one-step test forecasts.

| Output in `evaluation/` | Contents |
|---|---|
| `primary_comparison.csv`, `scores.csv` | Validation-selected supports and test deviance, count MAE and true-intensity RMSE. Scores also include continuous GLS and the sensitivity decision. |
| `recovery.csv`, `active_trajectory_recovery.pdf` | Directed relationship recovery by distance, training trajectory error, amplitude and correlation. |
| `path.csv`, `test_deviance_by_support.pdf` | Test deviance along each candidate path. Markers identify the validation choice. |
| `trajectories.csv`, `trajectories.pdf` | One prespecified active cross pair per distance class under moderate mixed dynamic truth. Shading gives the continuous dynamic physical GLS pointwise 90% posterior interval. |
| `chains.csv`, `chain_jaccard.csv`, `diagnostics.csv` | Per-chain estimates, support agreement, split Rhat and ESS. The compact archive includes tau and network RMS diagnostics. The full run writes all parameter diagnostics. |

In the recorded mixed dynamic q = 0.1 condition, physical dynamic GLS
selected 41 of 44 true pairs, including all 20 cross pairs, with zero false
positives. The constant-affinity dynamic comparator selected 19 true pairs
and had slightly lower test deviance (1.07275 versus 1.07368).
For physical static truth, the same primary rule chose all 576 pairs.
All 18 GLS fits missed at least one of the two network RMS convergence
thresholds (split Rhat ≤ 1.01 and ESS ≥ 400). This single paired panel
provides within-panel contrasts only.

