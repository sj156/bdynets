# Chicago Divvy

Start with the [24-route study](study/README.md) for GLS, adaptive GLS and GLSS. The [design](study/DESIGN.md) covers annual smoothing and forecasts three and 24 hours ahead. Preview the publication schedule from the repository root without fitting any models.

```sh
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=plan --profile=publication
```

## Earlier analyses and examples

- [Workstation benchmark](workstation/README.md) contains the historical models and competitors. The current study still reads the frozen trip counts and lag history from this directory.
- [Figures 6 and 7](figures-6-7/README.md) reproduce the earlier plots from saved posterior summaries.
- [Rolling forecasts](legacy-rolling/README.md) compare GLSS with Graph WaveNet using an external revisions archive. The old [run.py](run.py) command forwards to this experiment.
- [One-day walkthrough](../../README.md#cases-for-collaborator-review) uses [prepare.R](prepare.R) and the [example report](../../reports/divvy.Rmd) for six routes.
