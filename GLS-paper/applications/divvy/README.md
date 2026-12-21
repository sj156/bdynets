# Chicago Divvy

**Adaptive GLS** is recommended. See the [GLS family code](gls/) and [shared results guide](../RESULTS.md).

Use the [24-route study](study/README.md) for GLS, adaptive GLS and GLSS. It covers annual smoothing, three-hour forecasts and direct 24-hour forecasts. The [design](study/DESIGN.md) explains how forecast origins and route histories are constructed.

[Run the pilot](study/README.md#run-the-pilot) · [Run the full study](study/README.md#run-the-full-study) · [R driver](../../tools/divvy-study.R)

## Earlier analyses and examples

- [Workstation benchmark](workstation/README.md) contains the historical models and competitors. The current study still reads the frozen trip counts and lag history from this directory.
- [Figures 6 and 7](figures-6-7/README.md) reproduce the earlier plots from saved posterior summaries.
- The [historical rolling experiment](legacy-rolling/README.md) used a separate revisions archive.
- [One-day walkthrough](../../README.md#cases-for-collaborator-review) uses [prepare.R](prepare.R) and the [example report](../../reports/divvy.Rmd) for six routes.
