# Dynamic count networks · manuscript workflow

Snapshot of 15 December 2026, reviewed against sj156/bdynets at a3c6818. The two questions are which series predict each target and which lag effects change together. Forecasts, effect screening and sparse selection have different evaluation criteria.

This archive uses `adaptive` and “Adaptive GLS” for **Pooled GLS**, the simplified working model. The [dated report](../reports/adaptive-gls-results.md) is a checksummed input to `build.R` and retains its original model labels.

## New application runs

Use the [Chicago workstation guide](../applications/chicago-workstations/README.md) for the 2017 GLS and RE-GLS comparison. The 2015 results below belong to a different panel and evaluation year.

The [Divvy](../applications/divvy/study/README.md), [Chicago burglary](../applications/chicago-crime/study/README.md) and [PeMS](../applications/pems/study/README.md) guides cover fresh comparisons of GLS, Pooled GLS and GLSS. Their reports are separate from the frozen tables below. Generating a new application report leaves the manuscript inputs unchanged.

## Rebuild the saved comparisons

From the repository root with R and the digest package, choose a new output directory. Neither command starts MCMC or writes to the manuscript.

~~~sh
Rscript --vanilla GLS-paper/manuscript/build.R "$PWD/dec15-tables"
Rscript --vanilla GLS-paper/manuscript/check.R "$PAPER"
~~~

Set PAPER to the folder containing GLS-main.tex. The first command checks SHA-256 hashes, generates the TeX rows for paper/results and writes supporting CSVs. The second runs missing-panel, duplicate and pairing checks, rebuilds in a temporary directory, and compares every generated fragment to its inclusion in the paper. Omit the paper argument to test the code alone. A successful build establishes agreement with the saved evidence. Assess convergence separately from the chain diagnostics. Never update checksums just to bypass a mismatch.

## Coverage by research question

| Analysis | Evidence used for this paper | New runs and limits |
|---|---|---|
| 1. Dependence under graph error | 50 matched panels per map, T=50. Recompute the nine forecast rows, paired MAE changes and support statistics from study1-scores.csv. An empty screen contributes zero F1 and undefined precision. | [Study 1](../study1-README.md). Historical vanilla GLS and Pooled GLS samplers differ. The two Pooled GLS comparison tables still require the complete Pooled GLS archive. Do not extrapolate the six-panel interim export. |
| 2. Directed grid | signal.csv and study2-scores/recovery.csv give 10 replicates per setting. Compare continuous MAE with validation-selected DSS F1. The archived vanilla half of the pooling table is recomputed from 540 rows. | [Study 2](../study2-README.md). Keep signal strengths 0, .10, .15 separate from the older .20 pilot. Use the same graph affinity for the static/dynamic contrast. |
| 3. Propagated and local surges | Three complete cells of 50 matched panels. Use the full 250-period test window, intensity RMSE, higher-is-better log score and network minus own-history MAE. The separate first-bin pilot uses 40 target observations per case. | [Study 3](../study3-README.md). The fourth cell is pending. Recompute all matched comparisons and diagnostics before replacing the interim snapshot. |
| 4. Sign reversal | Published vanilla GLS and GLSS summaries across four strengths, 50 panels each. Only the first replicate per strength was checked against an original panel. The remaining panel identifiers describe regenerated inputs. | [Study 4](../study4-README.md). Aggregate recovery and forecast rows can be typeset. No individual historical fit records are supplied. Competitor rows and change-point results remain separate. Pooled GLS results are pending. |
| Chicago | The three formal rows of Table 10 use the saved 2015 forecasts. The table build retrieves the fourth row with shared calendar slopes from the [archived annual.csv](https://github.com/sj156/bdynets/blob/5f2d2a7db3b1c58fb11d8394eb72056ed33d069f/GLS-paper/manuscript/inputs/annual.csv) and verifies its SHA-256 digest. | The 2015 test year informed development. For shallow clones, point `GLS_CHICAGO_ARCHIVE` to a directory containing that archived file. The [2015 comparison](../applications/chicago-crime/README.md) now uses hierarchical slopes. |
| Divvy | Recompute MAE, RMSE, interval widths, coverage and total point errors from both 4,500-draw summaries. Retain the saved log scores and aggregate intervals. The annual three-hour coefficient paths produce divvy-monthly.csv. | [Workstation archive](../applications/divvy/workstation/README.md). A full fit has 50,000 iterations per chain. The annual 270-term reconstruction and the 636-term August forecast selection answer different questions. The publication profile runs ten chains. A smaller worker budget runs them in batches. |
| PeMS | Reconcile the 12-detector GLS pilot against date and detector subtotals. Pooled RMSE uses weighted squared errors. | The build reads frozen tables from Git revision 295fb9b. For shallow clones, set GLS_PEMS_ARCHIVE to the directory containing those five checksum-verified CSVs. Keep the 12-detector results separate from the 184-detector analysis and the [older 90% interval comparison](../applications/pems/workstation/README.md). |

## Inputs and refreshes

- The Study 1 and grid replicate CSVs come from the paper's study-reports directory. The Linux handoff supplied study2-saved.csv and the Study 4 published-gls files. The Pooled GLS grid and surge summary source is [the dated report](../reports/adaptive-gls-results.md). By default these Pooled GLS rows are **rounded summary exports**. They are not independent re-estimates.
- To verify those rows from Linux, point GLS_LINUX_INPUTS at the bundle's inputs folder and rerun build.R with a new output path. It reads study2-directed-grid/reports/gls-family/forecast_by_replicate.csv and study3/adaptive/03-surges job records. It checks matching keys, panel identities, job hashes and agreement at displayed precision. It deliberately fixes the same three scenarios. For the next analysis add the fourth only after verifying all pairs, then update the scope, denominators, scores and prose together.
- calendar.csv contains only the grid comparison. The full Divvy workstation output is preserved in [divvy-full.csv](inputs/divvy-full.csv). The build extracts its 18 overall rows into divvy-full.csv and writes divvy-full.tex for the two GLS variants. These 450-draw scores are separate from the 4,500-draw replay.
- surge-pilot.csv contains the earlier matched first-bin comparison and other windows.
- divvy-competitors.csv contains only benchmark rows from the summer count-score export. Its older 450-draw GLS rows were excluded. The 3-hour summary and observations are tracked under applications/divvy. The 24-hour summary, scores and annual lag paths come from the 4,500-draw replay and annual checkpoint analysis.
- To regenerate Divvy inputs from the archived workstation run, launch forecast-intensity-bands.R from an empty directory with arguments 3h or 24h, the results parent and 4500. Run divvy-lag-coefficients.R with the annual-gls path. These need the original chain chunks and compatible package. Compare outputs before replacing inputs. For Chicago run the formal report.R on a staged copy containing forecasts and pnar. The Pooled GLS model in the frozen forecast manifest has baseline.R SHA-256 24d8d828625331aaabc35ccfd752a20ca46f375a59911f717b5c32e1526d6205.
- For new fits, install the checkout and use the linked study guides. First inspect the plan for each arm under GLS-paper/tools with --action=plan, an explicit --results-dir and --cores. For the transferred simulation jobs follow [the Linux guide](../remote-README.md). Preserve original draws, restart states and input manifests. A rerun with a changed sampler is a new comparison.
- Remaining work includes the missing comparisons above, the remaining appendix diagnostics and figures and rerunning from the raw archives. This build does not regenerate the entire paper from data. Keep the current snapshot separate from the next simulation round.

## Dry check across machines

Run from the root of a full checkout. No fitting or generation of simulation panels is requested. The local planners use a temporary output root, since the PeMS planner prepares its data cache. The optional second argument checks the transferred inputs and plans the three Pooled GLS studies. Input verification is separate from checking completed jobs.

~~~sh
Rscript --vanilla GLS-paper/manuscript/dry-check.R "$PAPER" "$HANDOFF_INPUTS"
~~~

Omit the second argument on machines without the handoff. Omit both to test just the plans and rendering without comparing against a manuscript. The check uses temporary synthetic records to test both reporting readers, including missing pairs, duplicates, altered records, and incorrect panel assignments. They are never used for paper outputs.

For independent returns, run either command below on the machine with that study. GRID_CSV is the combined forecast_by_replicate.csv from the hierarchical grid report. SURGE_DIR is the study3/adaptive/03-surges folder containing config.rds and the scenario directories. Leave GLS_LINUX_INPUTS unset when using individual paths.

~~~sh
GLS_GRID_SCORES="$GRID_CSV" Rscript --vanilla GLS-paper/manuscript/check.R "$PAPER"
GLS_SURGE_JOBS="$SURGE_DIR" Rscript --vanilla GLS-paper/manuscript/check.R "$PAPER"
~~~

A selected study must agree with the December cohort at the published precision. The other study uses the dated report. A build writes adaptive-evidence.csv showing the route taken for each. Only the original three matched surge cells enter this check. Later runs require a separate refresh before replacing published values.

[Display status](display-status.csv) indexes the retained displays from the December draft. Status describes the analysis, while the dry-check column records evidence available to this script. Formally done does not certify chain convergence. Keep data-only displays unless their inputs change. Use the label field across revisions because page and display numbers can move. Set \showresultstatusfalse in GLS-main.tex to hide the draft annotations.
