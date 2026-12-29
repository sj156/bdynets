# NYC Yellow Taxi OD

**External inputs required to rebuild.** [All examples](../)

Read the [HTML report](nyc-taxi-od-report.html) or open the
[morning map](maps/nyc-od-morning.png), [evening map](maps/nyc-od-evening.png)
and direction matrices for [morning](maps/nyc-od-directions.png) and
[evening](maps/nyc-od-directions-evening.png).

The example follows January 14, 2026 yellow taxi pickups between JFK or
LaGuardia and four Midtown Manhattan taxi zones. The morning map represents
07:00–10:00 and the evening map represents 16:00–19:00 in
`America/New_York`. Both maps use all 16 directed pairs in scope and share
the same viewport and the classes calculated by `bdynets::traffic_od_map()`.

| File | Purpose |
|---|---|
| [prepare.R](prepare.R) | Reads the supplied Parquet and TLC zone files, builds the zone-level OD input, prepares both windows and writes the summary tables. |
| [scripts/prepare-input.R](scripts/prepare-input.R) | Selects departures by time window, aggregates directed OD pairs and writes the zone tables. |
| [run.R](run.R) | Renders the report and optionally exports the figures and prepared data. |
| [nyc-taxi-od-report.Rmd](nyc-taxi-od-report.Rmd) | Executable source-to-figure walkthrough. |
| [data/README.md](data/README.md) | Scope, field dictionary, source files and metadata. |

## Run from this example directory

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Place the inputs listed in the [data guide](data/README.md) under `data/` before running the example.
The Parquet reader requires PyArrow in the interpreter called by `python3`.
Install it with `python3 -m pip install pyarrow`. For rendering, install
`rmarkdown` and `knitr` in R and make Pandoc available.

```sh
Rscript run.R
Rscript run.R 16:00 --offline
Rscript run.R 07:00 --offline --export --output-dir nyc-od-export
Rscript prepare.R nyc-od-prepared
```

The report always draws both windows. Pass `07:00` or `16:00` to select the
worked pickup window. The local basemap covers Midtown and the two airports
and includes the TLC zone boundaries and example labels. `--no-basemap`
removes these layers together. Export writes two maps and two direction
matrices to `maps/` and the complete OD input and CSV tables to
`prepared-data/` inside the new export directory. The
`prepared-data/zones/` subdirectory holds the source-to-zone preparation.
Choose a new directory for each export.

After running `Rscript prepare.R nyc-od-prepared`, draw the 16:00 window
with the same labels and layout as the evening map in the report.

```r
bdynets::traffic_od_map(
  "nyc-od-prepared/od-frames.rds", time_label = "16:00",
  basemap = "data/basemap-cache/nyc-tlc-zones.geojson.gz",
  bounds = c(-74.030, -73.735, 40.615, 40.820),
  title = "Yellow taxi trips | Midtown and the airports", legend_title = "Taxi trips",
  subtitle = "Evening pickups · 16:00–19:00 | January 14, 2026 · New York local time",
  caption = "Arrows connect TLC taxi-zone representative points.",
  width = 9, height = 6, dpi = 180,
  output_file = "nyc-evening.png", draw = FALSE
)
```

The [prepared input guide](../../bdynets/inst/INPUT-FORMAT.md) describes the
package interface. The [source manifest](data/raw/source-manifest.csv) records
the delivered input hashes.
