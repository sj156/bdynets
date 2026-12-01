# Replicated count-network experiments

| Study | Run guide |
| --- | --- |
| 1. Graph error | [Recover incoming neighbors under map error](../study1-README.md) |
| 2. Directed grid | [Run the multi-panel protocol](../study2-README.md) or [reproduce both manuscript subsections](directed-grid/README.md) |
| 3. Upstream surges | [Compare forecasts after surge onset](../study3-README.md) |
| 4. Sign reversal | [Generate panels, fit models and collect results with the Study 4 driver](04-sign-reversal/README.md) |

## Shared options for Studies 1–3

Run from the repository root. Each study has a GLS driver and a competitor driver. Both print a plan when called without arguments.

1. Generate panels once with `--action=data`.
2. Run each arm with `--action=run` on the same panels, in either order.
3. Collect scores and render the joint report once with `--action=report`.

Use the same `--output` throughout. To reuse frozen panels in a new run directory, pass the same `--data-root` and new `--output` to both arms and the report command.

| Option | Use |
| --- | --- |
| `--profile` | Full runs default to replicates 1–50. Smoke and pilot runs default to one. |
| `--scenario`, `--method` | Select one name or a comma-separated list. |
| `--replicate` | Select IDs, for example `1:5` or `1,3`. |
| `--cores` | Budget workers across panels and chains. Divide available cores across simultaneous jobs. |
| `--chunk-size`, `--checkpoint-every` | Set retained draws per chunk and MCMC iterations between checkpoints. Repeat an interrupted fit with matching options to resume. |

## Results for Studies 1–3

| File | Contents |
| --- | --- |
| `panels.csv` | Scenario, replicate, seed, panel path and checksum |
| `jobs.csv`, `failures.csv` | Scheduled jobs and failed or pending fits |
| `provenance.csv` | Code and runtime identities for verifying cached fits |
| `comparison.csv` | Scores by metric, window, method and replicate |
| `paired-replicates.csv`, `paired.csv` | Method-minus-reference differences and summaries with panel-level Monte Carlo standard errors |

Check the number of matched panels and nonfinite differences before interpreting a comparison. Empty windows and undefined precision or recall yield missing scores. Each fit directory also contains validation paths and MCMC diagnostics.

Dynamic GLS reports continuous forecasts and two sparse selections. DSS takes the smallest graph within one paired block standard error of the validation minimum. The tolerance rule takes the smallest graph within 0.7% of continuous validation deviance. Forecasts are sequential and one step ahead. For the replicated grid, `support-path.csv` scores the frozen candidate graphs on the test window after validation selection.
