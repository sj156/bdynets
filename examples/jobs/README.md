# Census job-to-job flows

**External inputs required to rebuild.** [All examples](../)

Open the [HTML report](network-research-report-jobs.html) for the data, code and figures.
The [data guide](data/README.md) documents the local inputs and fields.
Figures include [California outbound moves](maps/j2jod-california.png).

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Place the inputs listed in the [data guide](data/README.md) under `data/` before running the example.
With R Markdown, knitr and Pandoc installed, run these commands here.

```sh
Rscript run.R
Rscript run.R --export
```

The second command also exports the PNG to `maps/`. When running the
visible report code with `Rscript`, it writes `j2jod-california.png` in the
working directory.

The report passes Census workplace-state representative coordinates and
estimated job-change counts to `traffic_od_map()`. The map uses a local
OpenStreetMap background and Census state outlines.
