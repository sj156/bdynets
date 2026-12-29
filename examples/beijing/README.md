# Beijing simulated entry flow

**External inputs required to rebuild.** [All examples](../)

Open the [08:00 map](maps/beijing-flow.png).

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Place the inputs listed in the [data guide](data/README.md) under `data/` before running the example.
Run the commands and report blocks from this example directory. `prepare.R` converts this case’s source data. `scripts/prepare-input.R` aligns the road and time tables and writes the prepared RDS files. `run.R` builds the report and handles exports.

The `beijing-traffic-report.html` (local) follows the supplied simulator CSV and network HTML through to a Flow map. The CSV has 378,000 observations for 2,100 directed road pairs on simulation day 10. It includes the original 22 fields and covers 08:00–08:59, 14:00–14:59 and 18:00–18:59. The simulator records the all-lane entry rate for each directed road in vehicles/hour, once per minute. The time column counts minutes since simulation midnight.

## Start from the supplied data

Run the [report's R blocks](beijing-traffic-report.Rmd) in order from a fresh session in this example directory. They use the installed `bdynets` package and the source conversion in `prepare.R`.

1. Read the minute observations from `data/raw/output_LinkTDMOE.csv` and the directed road geometries from `data/raw/saturation_dynamic_leaflet_osm_osmgeom.html`.
2. Join by directed node pair. Save the native minute matrix and matched geometries as `source.rds`. Average the rates within each five-minute interval and write the 2,100 mapped roads and 36 clock starts to the preparation tables in `input.rds`.
3. Align the observations by time and road ID in `flow-frames.rds`, the standard drawing input. Pass it to `traffic_flow_map()` and select a frame. The report uses 08:00 by default.

The [data guide](data/README.md) lists the inputs and fields. The
[supplied-file manifest](data/raw/source-manifest.csv) records source file sizes
and checksums.

## Prepare the drawing input

From this example directory, run the conversion on the supplied files.

```sh
Rscript prepare.R prepared
```

The drawing input is `prepared/flow-frames.rds`.

The [source register](data/original-sources.csv) identifies the supplied inputs and their providers. The installed package’s `INPUT-FORMAT.md` documents the Flow drawing input.

## Render or export

```sh
Rscript run.R
Rscript run.R 08:00 --export
Rscript run.R 08:05 --export --no-basemap --output-dir output-0805
```

Edit `plot_time` in `beijing-traffic-report.Rmd` to change the default from
08:00. A clock argument overrides it for that run. Choose a five-minute
start in 08:00–08:55, 14:00–14:55 or 18:00–18:55. Rendering uses the installed
package, rmarkdown, knitr and Pandoc. It reads the OpenStreetMap
background from `data/basemap-cache/` by default. Use `--no-basemap` to omit it.

`run.R` rebuilds `beijing-traffic-report.html`. The report draws the selected
time once using the network’s original geographic extent and a narrow margin. With
`--export`, it saves the 36 prepared frames under `output/prepared-data/` and
copies that figure to `output/maps/beijing-flow.png`. Use `--output-dir` to
select a new export directory.

The preparation export includes `roads.csv` (road attributes),
`road-vertices.csv` (ordered coordinates) and `flow.csv` (five-minute observations).
`data-dictionary.csv` explains their fields. `metadata.json` records the clock
and units, `source-files.csv` lists the inputs, and `checksums.csv` records the
generated files.

## Use the prepared drawing input

Draw the 08:00 frame using the drawing input from `prepare.R`.

```r
bdynets::traffic_flow_map(
  "prepared/flow-frames.rds", time_label = "08:00",
  basemap = "data/basemap-cache/beijing.geojson",
  output_file = "beijing-flow.png", width = 10, height = 8.6, dpi = 180,
  draw = FALSE, full_extent = TRUE, padding = 0.04
)
```

The [prepared input guide](../../bdynets/inst/INPUT-FORMAT.md) describes the
same drawing format for your own data.

In an interactive R session, run the visible report blocks in order to draw on the current graphics device. Preparation uses a temporary directory. To run from a terminal and retain the report, maps and prepared inputs, use `Rscript run.R --export`.

## Prepare a background for another extent

See the [prepared input guide](../../bdynets/inst/INPUT-FORMAT.md#prepare-an-openstreetmap-background) for preparing map context for another extent.
