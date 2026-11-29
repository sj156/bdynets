# Sign-reversal pilot, replicate 001

This archive (about 2 MiB) contains the four observed pilot panels and the inputs used to produce the paper's sign-reversal figures and forecast table. Each strength (0.15, 0.20, 0.25 and 0.30) has one independently generated panel. All seven forecasting methods were evaluated on the same 30 series at the same 75 test times within a panel.

| Path | Contents |
| --- | --- |
| `panels.csv`, `rho-*/{panel,truth,rng-stream}.rds` | Frozen panels, true networks, random-number streams and checksums |
| `rho-*/methods/gls-dynamic/` | Full GLS and GLSS forecasts, pair-level estimates, validation path, chain signs and support agreement |
| Other folders in `rho-*/methods/` | Five competitors' test means and scores, the inputs used to verify them and the native PDP support and changepoint results |
| `evaluation/` | Structure recovery, training lag correlations, chain diagnostics, GLS comparisons and retrospective changepoints |
| `paper-evaluation/` | Panel-level scores for 28 panel/method combinations, their 2,100 method/time scores and the LaTeX table rows |
| `figures/` | The two paper figures in vector PDF format |

Run the following from the study directory. The first command verifies the frozen data and recomputes scores from the retained predictions. The remaining commands regenerate the figures and the single-replicate summary.

```sh
mkdir -p results/reference-check
Rscript --vanilla score_paper_forecasts.R reference/pilot-001 results/reference-check/scores
Rscript --vanilla plot_paper_pilot.R reference/pilot-001 results/reference-check/GLS-sign-reversal-pilot.pdf
Rscript --vanilla plot_forecast_benchmarks.R results/reference-check/scores/by-time.csv results/reference-check/GLS-sign-reversal-forecasts.pdf
Rscript --vanilla summarize_replicates.R reference/pilot-001 1 1 results/reference-check
```

Each observation in the replicate summary is a mean over 2,250 held-out counts. With one panel per strength the summary displays individual points. Estimating variation across independently generated panels requires additional replicates. The study README gives the full fitting and replication commands for generating posterior chains and extending the experiment.
