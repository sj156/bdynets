# Seoul road flow and Hangang Bridge

**External inputs required to rebuild.** [All examples](../)

[Read the Seoul road flow report](seoul-flow-report.html). The maps compare
three hours on September 16, 2026 (Seoul local time, KST). They share 215
official directional links and the same flow classes with boundaries every
500 vehicles per hour from 500 to 3,000. The final figure shows the northbound and
southbound hourly counts at Hangang Bridge, counter C-09.

| Figure | Window |
|---|---|
| [08:00 flow](maps/seoul-flow-0800.png) | 08:00–09:00 |
| [14:00 flow](maps/seoul-flow-1400.png) | 14:00–15:00 |
| [18:00 flow](maps/seoul-flow-1800.png) | 18:00–19:00 |
| [Hangang Bridge](maps/seoul-hangang-flow.png) | 24 hourly observations in each direction |

The [data guide](data/README.md) describes the supplied files, coverage,
match criteria and fields. The generated `roads.csv`
records the official link IDs, station directions and matching evidence.

## Run from this example directory

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Place the inputs listed in the [data guide](data/README.md) under `data/` before running the example.
Preparation and rendering use `python3` with
openpyxl, Shapely 2 and pyproj. Install them in the Python environment
you use for this example:

```sh
python3 -m pip install openpyxl "shapely>=2,<3" pyproj
```

Rendering also needs `rmarkdown`, `knitr` and Pandoc. The workbook, link tables
and street background work offline once copied locally. Run the blocks in [seoul-flow-report.Rmd](seoul-flow-report.Rmd) in order from this directory.

```sh
Rscript run.R
Rscript run.R 14:00 --offline
Rscript run.R --offline --export --output-dir seoul-flow-export
Rscript prepare.R seoul-flow-prepared
```

Use a new directory for each export. The report draws maps with `traffic_flow_map()`. It extracts the two bridge
series with `traffic_trend()` and plots them with `network_trend()`. A whole-hour argument to `run.R` selects the
worked observation. The plot times stay fixed.

Both R entry points read the supplied TOPIS workbook and service-link
tables. In the export’s `prepared-data/` directory, `flow-frames.rds` contains
all 24 hourly counts for the 215 matched links and `hangang-bridge/flow-frames.rds`
contains both directions at Hangang Bridge. The export also includes the four
figures under `maps/`.
