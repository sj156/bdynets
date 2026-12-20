# PeMS freeway forecasts

Use `GLS-paper/tools/pems-study.R` from the repository root for the three-method comparison. It runs only GLS, adaptive GLS and GLSS. The existing PeMS driver provides the two parent fits. This entry point adds a quality-masked projection of vanilla GLS and an independent report. The required CSVs and R data are inside the tracked Orange County archive, which the data reader opens automatically. No manual extraction, GPU or separate package installation is needed.

## Reproduce the 12-detector pilot

Use R 4.1+, a C++17 toolchain and Pandoc. The shared installer verifies an existing build before reusing it. If specifying a non-default library, give the same absolute `--library=...` argument to setup and the driver.

```sh
Rscript --vanilla GLS-paper/setup_environment.R
RESULTS="$PWD/results/pems/pilot"
Rscript --vanilla GLS-paper/tools/pems-study.R --action=data --profile=pilot --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/pems-study.R --action=plan --profile=pilot --results-dir="$RESULTS" --cores=3
Rscript --vanilla GLS-paper/tools/pems-study.R --action=run --profile=pilot --results-dir="$RESULTS" --cores=3
Rscript --vanilla GLS-paper/tools/pems-study.R --action=report --profile=pilot --results-dir="$RESULTS" --cores=1
```

Open `$RESULTS/pems/study/PeMS.html`. Both data and plan verify the panel and write data summaries without fitting. Pilot is the default. The existing 12-detector summary CSVs in `../pilot-results/` are historical checks for the two parents. The driver writes differences to `archive_check.csv` for the default pilot and seed. The old 184-detector workstation comparison used 90% intervals and a different sparse projection. It supplies no row in the new 95% table.

## Full study

Use a separate results parent on the computing machine. Keep the checkout, package build and absolute output paths fixed during a run. Use the same seed and profile for all actions. The default seed is 20260904. The full plan is suitable for inspecting inputs and the schedule before fitting.

```sh
RESULTS="$PWD/results/pems/full"
Rscript --vanilla GLS-paper/tools/pems-study.R --action=plan --profile=full --results-dir="$RESULTS" --cores=10
Rscript --vanilla GLS-paper/tools/pems-study.R --action=run --profile=full --results-dir="$RESULTS" --cores=10
Rscript --vanilla GLS-paper/tools/pems-study.R --action=report --profile=full --results-dir="$RESULTS" --cores=1
```

| Profile | Sites | Chains | Sweeps | Warmup | Predictive draws | DSS path draws | DSS validation draws | Penalties |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| smoke | 12 | 3 | 24 | 12 | 12 | 12 | 12 | 4 |
| pilot | 12 | 3 | 1,000 | 500 | 300 | 300 | 120 | 24 |
| pilot-long | 12 | 8 | 3,500 | 1,000 | 300 | 400 | 240 | 50 |
| full | 184 | 10 | 20,000 | 15,000 | 800 | 1,000 | 400 | 100 |

`--profile=publication` aliases `full`. The default schedule runs vanilla GLS with GLSS and then adaptive GLS. Add `--model=vanilla` or `--model=adaptive` to run a single parent. Omit the selector for the joint report. Repeat a run in place to resume its checkpoints and completed validation candidates. The sampler may use fewer workers than requested when physical core detection is unavailable. Adaptive fitting uses one worker on Windows to preserve the custom calendar update.

## What this application measures

1. Forecast the next retained 15-minute count, with the 06:00–08:45 slots as a secondary morning comparison. Estimate parameters on June 1–10, 2026 (eight workdays), choose the projection on June 11, 12 and 15, and evaluate on June 16–18. The filter assimilates each working count after forecasting. Lags 1 and 480 follow the workday clock, so Friday 23:45 precedes Monday 00:00. Daily and weekly calendar regressors use calendar time.
2. Compare the two parent baselines with the same directed graph, lags and forecast origins. Adaptive GLS partially pools intercepts and eight Fourier slopes and adds a shared slope on log(1 + mean of the last five same-slot workday counts). The comparison combines both changes. The models retain their existing proposal and discount sampling settings.
3. Define GLSS by an intensity-weighted nonnegative projection of the vanilla training draws. Protect all own lags. Use the sparsest candidate within one paired standard error of the best validation NLPD, including own-only and full endpoints. Sum cell losses within slots and scale to reproduce pooled loss per valid count. Use circular blocks of 96 retained slots, and show what happens when each validation day's losses are omitted. Prediction draws use the parent seed and draw order. The selected weights stay fixed while the filter updates through validation and test.
4. Compare all three methods on the same raw valid targets. The pilot has 3,455 valid test cells. The full panel has 52,127 valid validation cells and 51,544 valid test cells. Only 181 of 184 detectors have test observations. Preserve the three unavailable sites with zero observations and missing scores. Their absence cannot count as a win. Report interval coverage and width alongside RMSE, MAE and NLPD. The short time span limits generalization across days.

## Reuse and interpretation

- Reuse the panel, directed links, masks, history matrices, fixed detector indices and split. The 12-site graph has 19 directed neighbor links. The full graph has 254. The same 12 targets gain 11 incoming links in the full analysis. Compare them on exactly the same 3,455 test cells before interpreting the network-wide summary. Changing the rest of the network also changes pooling and the shared state.
- Use two fresh fits on the full graph and recompute the projection. The short pilot and the full comparison share the same test dates. Earlier analyses already examined those dates. The full experiment extends network coverage and remains exploratory.
- Invalid June working counts equal their lag-480 inputs. They update the common state, but cannot enter validation losses or test scores. The clean-history sensitivity also excludes cells with an invalid direct lag or same-slot history input. It does not undo past state updates. The supplied May working histories have no raw quality indicators. In the full network, 268 May inputs for segments 957 and 958 are fractional. Their source imputation cannot be reconstructed from this panel alone. May lags enter training only. The analysis reproduces results starting at the prepared panel.
- Segment 437 on northbound I-5 had the highest training mean in the full panel and lies outside the fixed pilot. The full data check records its morning history. Do not present its forecasts as pilot results.
- Inspect network RMS, discount occupancy and effective sample sizes before using the model for upstream link interpretation. Frozen discount chains, poor interval coverage and differences between chains deserve separate discussion. Increasing the detector count does not address a short evaluation period or guarantee calibration.

The report directory includes `scores.csv`, `by_date.csv`, `by_station.csv`, `cells.csv`, `dss.csv`, `terms.csv`, `validation.csv`, `diagnostics.csv`, `acceptance.csv` and data checks. The projection directory `$RESULTS/pems/glss/` retains the selected weights, candidate matrices, draw IDs and masked losses. For a standalone no-fit regression check in an R environment with the checkout installed, run `Rscript --vanilla GLS-paper/applications/pems/study/check.R` from the repository root.
