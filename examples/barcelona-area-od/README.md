# Barcelona area OD

**External inputs required to rebuild.** [All examples](../)

[Open the report](barcelona-area-od-report.html) or see the [input dictionary](data/README.md).

On 17 September 2024 the busiest morning hour was 08:00–09:00 and the
busiest evening hour was 18:00–19:00, based on trips between 139 zones.
The maps show the 100 largest directed pairs per hour. The matrices cover
the ten Barcelona city districts before ranking. The time windows come from
the highest interzonal totals among starts 06–10 and 16–20 local time.

| Local time | Study area | City districts |
|---|---|---|
| 08:00–09:00 | [Map](maps/barcelona-od-morning.png) | [Matrix](maps/barcelona-od-matrix-morning.png) |
| 18:00–19:00 | [Map](maps/barcelona-od-evening.png) | [Matrix](maps/barcelona-od-matrix-evening.png) |

From the project root, run `R CMD INSTALL bdynets`. Place the files listed in the [data guide](data/README.md) under this example’s `data/` directory. With data.table, knitr, rmarkdown and Pandoc available, run
`Rscript run.R` here. All input files and the street background are local.
The report executes the blocks in [prepare.R](prepare.R) and writes the
two-frame `data/barcelona-od-frames.rds` and four figures. To inspect the full hourly table in R,
run `source("prepare.R")` followed by `prepare_barcelona()$hourly`.
