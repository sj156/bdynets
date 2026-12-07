# Reproduce Divvy Figures 6 and 7

From the repository root, install the local package and render the report with R Markdown and Pandoc available:

```sh
R CMD INSTALL bdynets
Rscript -e 'rmarkdown::render("GLS-paper/applications/divvy/figures-6-7/divvy-workdays.Rmd")'
```

Rendering writes the HTML report beside the Rmd and the two manuscript PDFs under its `figures/` directory. The report uses Cairo graphics and DejaVu Sans.

The report reads the tracked weekday counts, directed routes, and station groups from the adjacent `workstation/` archive and the Chicago street geometry from `examples/DivvyBike/data/basemap-cache/`. The two RDS files under `inputs/` contain timestamped route summaries from 4,500 posterior draws: mean intensity, 95% intensity bounds, and 95% predictive count bounds. The smoothing file covers June 29–July 3 and the one-step forecast file covers the August evaluation weekdays. Rendering uses these saved summaries directly and requires no external MCMC volume.
