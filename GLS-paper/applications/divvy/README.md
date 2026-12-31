# Chicago Divvy bike trips

The summer study compares four GLS models and benchmarks on 24 routes during August 2026 workdays.

| Step | Launcher guide |
| --- | --- |
| 1 | [Set up the study](../four-models/DIVVY.md#step-1-set-up-the-study) |
| 2 | [Check the plan](../four-models/DIVVY.md#step-2-check-the-plan) |
| 3 | [Run and review the forecasts](../four-models/DIVVY.md#step-3-run-and-review-the-forecasts) |

## Earlier annual study

**Included data.** The [annual archive](workstation/divvy-24-od-202511-202610-workdays.zip) contains weekday counts and network files for 24 routes. The [summer archive](workstation/divvy-summer-common-inputs.zip) supplies common benchmark inputs. The [station demo](../../../graphMoDE/applications/divvy/) uses a different panel.

The archived scores use “Adaptive GLS/GLSS” for **Pooled GLS** and its sparse projection. Pooled GLS is the simplified working model.

[Replication guide](study/README.md#run-the-full-study) · [Design](study/DESIGN.md) · [Full workstation scores](../../manuscript/inputs/divvy-full.csv) · [R driver](../../tools/divvy-study.R)

The study smooths one year of weekday departures and forecasts August counts three and 24 hours ahead. Each task fits vanilla GLS and Pooled GLS with ten chains each. Annual GLSS uses a sparse projection. July validation retained all 636 terms for forecasting.

## Completed workstation benchmark

Each horizon covers 4,032 route counts. Block 0 of the linked CSV gives the overall comparison across nine methods. The one-step horizon spans three hours.

| Horizon | Model | MAE | RMSE | 95% interval coverage |
|---|---|---:|---:|---:|
| Three hours | Pooled GLS/GLSS | 5.448 | 8.629 | 86.8% |
| Three hours | GLSS | 5.477 | 8.675 | 86.8% |
| 24 hours | Pooled GLS/GLSS | 6.074 | 9.796 | 83.9% |
| 24 hours | GLSS | 6.118 | 9.833 | 83.9% |

Pooled GLS had the lowest MAE and RMSE at both horizons. Both models undercovered. August outcomes informed development. Check chain diagnostics before interpreting posterior summaries.

## Publication files

The [workstation benchmark](workstation/README.md) used 450 predictive draws. Keep these results separate from the [4,500-draw manuscript replay](../../manuscript/README.md) and any fresh publication fit. The [figure sources](figures-6-7/README.md) use saved summaries. The [results guide](../RESULTS.md) describes the layout for new benchmark runs.

[Replication inputs and provider terms](../../../data/RIGHTS.md)
