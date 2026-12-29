# Taipei Metro OD

**External inputs required to rebuild.** [All examples](../)

Draw a morning and evening comparison for one day of Taipei Metro passenger journeys.

From the project root, run `R CMD INSTALL bdynets`. Place the files listed in the [data guide](data/README.md) under this example’s `data/` directory. Then run `Rscript run.R` in this directory with rmarkdown,
knitr and Pandoc available. The report reads the source files and local GeoJSON background.
Its conversion blocks come from [prepare.R](prepare.R).

Open the [report](taipei-metro-od-report.html) or the [data guide](data/README.md).
The report saves the [morning](maps/taipei-od-morning.png) and
[evening](maps/taipei-od-evening.png) maps, plus the six-station matrices for
[08:00](maps/taipei-od-matrix-morning.png) and [18:00](maps/taipei-od-matrix-evening.png).
`data/taipei-od-frames.rds` holds two hourly frames, each with the 20 largest
positive cross-station pairs. The matrices use the matched counts before ranking.
