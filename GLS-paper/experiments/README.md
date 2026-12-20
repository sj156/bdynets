# Replicated count-network experiments

| Study | Run guide |
| --- | --- |
| 1. Graph error | [Recover incoming neighbors under map error](../study1-README.md) |
| 2. Directed grid | [Run manuscript Sections 5.1 and 5.2 with separate GLS and benchmark arms](../study2-README.md) |
| 3. Upstream surges | [Compare forecasts after surge onset](../study3-README.md) |
| 4. Sign reversal | [Separate GLS and competitors R drivers](../study4-README.md) |

## Shared command syntax

Use [the six Study 1 commands](../README.md#reproduce-the-experiments) for all four studies. Change only the study number in the two filenames. Start with `--action=data`, then `--action=plan` and `--action=run` for each arm. Use the GLS entry point with `--action=report` for the joint results. Every command takes `--results-dir` and `--cores`. Study 1 can also preview the EDA immediately after generation.

The focused [Study 1 map comparison](../study1-README.md#does-knowing-the-map-improve-gls), [Study 2 demonstration](study2-pilot/demo.md), [Study 3 surge comparison](03-surges/publication/README.md) and [Study 4 matched reversals](04-sign-reversal/publication/README.md) have their own drivers with the same named options.

The standard drivers for Studies 1, 3 and 4 use the full schedule by default. Add `--profile=smoke` on a separate results root for a short test. Study 2 keeps the [six-model driver](study2-pilot/README.md) and its transfer tools for the ongoing comparison.

## Study 2 — the two manuscript subsections

Study 2 uses separate native R entry points for GLS and competitors, shared
fixed-seed inputs, bounded parallel workers and a joint summary.
Plan prints task counts and CPU allocation; run executes. Use
--study=both|signal|paired to select subsections. Follow the
[Study 2 guide](../study2-README.md) for the ten-replicate design and commands.

## Study 4 — sign reversal

Study 4 uses `tools/study4-gls.R` and `tools/study4-competitors.R`, with planning, inputs, scheduling, fitting and summaries
in separate R files. The [run guide](../study4-README.md) preserves the four
strengths, 50-replicate default, four-chain GLS and the native C++ PDP benchmark.

Full GLS fits in Studies 2, 3 and 4 use four chains of 15,000 iterations,
including 5,000 warm-up iterations, with `thin=1`: 10,000 retained draws per
chain. Their smoke profiles remain short execution checks. Use fresh result
directories when moving from the previous chain settings.

## Shared options for Studies 1 and 3

Run from the repository root. Studies 1 and 3 each have a GLS driver and a competitor driver. Both print a plan when called without arguments.

1. Generate panels once with `--action=data`.
2. Run each arm with `--action=run` on the same panels, in either order.
3. Collect scores and render the joint report once with `--action=report`.

Use the same `--results-dir` throughout. Existing split-root runs use their original `--output` and `--data-root` values.

| Option | Use |
| --- | --- |
| `--profile` | Full runs default to replicates 1–50. Smoke and pilot runs default to one. |
| `--scenario`, `--method` | Select one name or a comma-separated list. |
| `--replicate` | Select IDs, for example `1:5` or `1,3`. |
| `--cores` | Budget workers across panels and chains. Divide available cores across simultaneous jobs. |
| `--chunk-size`, `--checkpoint-every` | Set retained draws per chunk and MCMC iterations between checkpoints. Repeat an interrupted fit with matching options to resume. |

## Results for Studies 1 and 3

| File | Contents |
| --- | --- |
| `panels.csv` | Scenario, replicate, seed, panel path and checksum |
| `reports/jobs.csv`, `reports/failures.csv` | Scheduled jobs and failed or pending fits |
| `reports/provenance.csv` | Code and runtime identities for verifying cached fits |
| `reports/comparison.csv` | Scores by metric, window, method and replicate |
| `reports/paired-replicates.csv`, `reports/paired.csv` | Method-minus-reference differences and summaries with panel-level Monte Carlo standard errors |

Check the number of matched panels and nonfinite differences before interpreting a comparison. Empty windows and undefined precision or recall yield missing scores. Each fit directory also contains validation paths and MCMC diagnostics.

Dynamic GLS reports continuous forecasts and two sparse selections. DSS takes the smallest graph within one paired block standard error of the validation minimum. The tolerance rule takes the smallest graph within 0.7% of continuous validation deviance. Forecasts are sequential and one step ahead. Study 2 saves its forecast and recovery tables by replicate under `study2-directed-grid/reports/` as described in its run guide.

Legacy checkpoint checks use the source digests from revision `dda9994` for the exact storage-only revisions listed in [layout-source-ids.csv](layout-source-ids.csv). The two Study 4 script-set entries cover the removal of the archived single-panel plotters in the flat and split layouts. Only those exact script sets are interchangeable. Saved job records retain their original hashes.
