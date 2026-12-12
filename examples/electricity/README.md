# EIA-930 electricity interchange

Open the [HTML report](network-research-report-electricity.html) for the data, code and figures.
The [data guide](data/README.md) documents the local inputs and fields.
Figures include [06:00 UTC](maps/eia930-0600-utc.png) · [18:00 UTC](maps/eia930-1800-utc.png) · [24-hour series](maps/eia930-ontario-new-york.png).

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Restore the case’s `data/` files from the [example-data bundle](../DATA-SOURCES.md#restore-the-example-data) before running the commands.
With R Markdown, knitr and Pandoc installed, run these commands here.

```sh
Rscript run.R
Rscript run.R --export
```

The second command also exports the PNGs to `maps/`.

## Draw without geographic coordinates

The report calls the package's `network_layout()` before it selects the
plotted hours. The supplied node table already has schematic positions.
With a node table that contains only `node_id`, the same code calculates
positions from the network links. See the
[package's network plotting guide](../../bdynets/inst/INPUT-FORMAT.md#draw-a-network-without-geographic-coordinates).
