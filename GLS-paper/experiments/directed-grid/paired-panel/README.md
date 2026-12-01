# Recovery of signed, time-varying network relationships

This directory generates a paired panel across eight conditions, using seed
20261130. Each panel has 24 directed road segments, 576 candidate lag pairs
and consecutive windows of 1,200 training, 300 validation and 300 test times.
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
sequence, with three parallel chains per GLS fit. Each chain runs for
5,000 iterations, discards the first 4,000 and retains every subsequent
draw. Keep the run directory in place to resume completed chains on rerun.
The recorded results used R 4.6.1, bdynets 0.2.1 and glmnet 5.2. The current
generator checks all eight first-panel count matrices against the
[two-strength fingerprints](first-panel-signals.csv). The four 0.10 conditions
and the 0.15 mixed-dynamic condition retain the earlier design's counts.

For another forecasting method, generate the exact same inputs without
fitting the four models. A custom output path is shared by the data and
subsequent fits.

```sh
Rscript GLS-paper/experiments/directed-grid/paired-panel/run.R generate output/paired-grid
```

## Run the five external benchmarks

Following the core `full` command above, use its saved eight inputs to
fit PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet. The Python launcher
uses CPU by default and accepts `--device cuda` for a compatible GPU.
The [benchmark implementation](../benchmarks/README.md) describes the models
and software dependencies. Substitute the custom panel directory in the last
command if the core fits were saved elsewhere.

```sh
python -m pip install -r GLS-paper/experiments/directed-grid/benchmarks/requirements.txt
python GLS-paper/experiments/directed-grid/paired-panel/run_benchmarks.py GLS-paper/experiments/directed-grid/paired-panel/output/panel_001_q010_q015
```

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
validation times. A 0.7% deviance tolerance relative to continuous GLS gives
the sensitivity summary. Scoring uses 600 training draws for the DSS path,
150 for validation and the descriptive test path, and 600 for final rolling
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
