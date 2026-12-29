# Washington State Ferries

**External inputs required to rebuild.** [All examples](../)

Compare WSDOT quarterly ridership on a common set of ferry terminal pairs in Puget Sound and the San Juan Islands.

From the project root, run `R CMD INSTALL bdynets`. Place the files listed in the [data guide](data/README.md) under this example’s `data/` directory. Then run `Rscript run.R` in this directory with rmarkdown,
knitr and Pandoc available. The report reads the source files and local GeoJSON background.
Its conversion blocks come from [prepare.R](prepare.R).

Open the [report](washington-state-ferries-report.html) or the [data guide](data/README.md).
The report saves the [Q1](maps/washington-ferries-2026-q1.png) and
[Q3](maps/washington-ferries-2026-q3.png) maps, and the
[quarterly trend](maps/washington-ferries-quarterly-trend.png). The standard
Flow object is `data/washington-ferry-flow-frames.rds`.
