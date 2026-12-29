# Chicago Divvy · 24-route formal study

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
