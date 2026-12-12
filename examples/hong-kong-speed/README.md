# Hong Kong road speed around Victoria Harbour

Open the [Monday map](maps/hong-kong-speed-monday.png),
[Sunday map](maps/hong-kong-speed-sunday.png) or
[corridor speed curves](maps/hong-kong-corridor-speed.png).

The [report](hong-kong-speed-report.html) reads the speed archives and road
centerlines, prepares 48 hourly frames, and draws the two selected maps.
Both maps use the same 1,365 roads and the speed legend derived from the
complete 48-hour input. They show the 08:00–09:00 hour by default on Monday, 16 November and Sunday,
22 November 2026 in `Asia/Hong_Kong`.

## Files in this example

| File | Purpose |
|---|---|
| [prepare.R](prepare.R) | Builds the hourly road and speed tables from the two supplied speed ZIPs and the centerline KMZ. |
| [scripts/read-source.R](scripts/read-source.R) | Calls the Python reader and interprets the observation timestamps in R. |
| [scripts/prepare-input.R](scripts/prepare-input.R) | Writes the parsed source data, hourly tables and aligned Speed frames. |
| [run.R](run.R) | Renders the report and optionally exports prepared data and all three figures. |
| [hong-kong-speed-report.Rmd](hong-kong-speed-report.Rmd) | Report with the preparation and drawing steps. |
| [data/README.md](data/README.md) | Sources, fields, coverage and offline background. |

## Run from this example directory

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Restore the case’s `data/` files from the [example-data bundle](../DATA-SOURCES.md#restore-the-example-data) before running the commands.
Preparation and rendering use `python3` and its
standard library. Rendering also needs `rmarkdown`, `knitr` and Pandoc. The
case uses the installed package’s R dependencies, including `data.table`,
`jsonlite` and `digest`. Run the blocks in [hong-kong-speed-report.Rmd](hong-kong-speed-report.Rmd) in order from this directory.

```sh
Rscript run.R
Rscript run.R 09:00 --no-basemap
Rscript run.R 08:00 --offline --export
Rscript run.R --export --output-dir hong-kong-speed-export
```

The default report hour is set by `plot_time` in the R Markdown. A clock
argument selects the same hour on both dates and moves the marker on the
corridor chart. The basemap is read from the local data bundle. `--no-basemap` omits it.
Without `--output-dir`, export writes to a new `output/` directory.

## Prepare or draw without rendering the report

```sh
Rscript prepare.R hong-kong-speed-prepared
```

The preparation writes `source.rds`, `input.rds`, `speed-frames.rds`, CSVs,
a field dictionary, metadata and source checksums. Draw one of the times
from the complete series. The prepared time label includes the date because
each local hour occurs twice.

```r
bdynets::traffic_speed_map(
  "hong-kong-speed-prepared/speed-frames.rds",
  time_label = "2026-11-22 08:00",
  basemap = "data/basemap-cache/hong-kong-centerlines.geojson.gz",
  output_file = "hong-kong-sunday.png", draw = FALSE,
  full_extent = TRUE, padding = 0.04
)
```

The [prepared input guide](../../bdynets/inst/INPUT-FORMAT.md) describes
the drawing object. The report's corridor chart calls
`bdynets::traffic_trend()` for the mean of the hourly road values and uses
its plot method with a shared day clock.
