# BTS T-100 domestic flights

**External inputs required to rebuild.** [All examples](../)

Open the [HTML report](network-research-report-aviation.html) for the data, code and figures.
The [data guide](data/README.md) documents the local inputs and fields.
Figures include [JFK departures](maps/bts-t100-jfk.png).

From the repository root, install `bdynets` with `R CMD INSTALL bdynets`.
Place the inputs listed in the [data guide](data/README.md) under `data/` before running the example.
With R Markdown, knitr and Pandoc installed, run these commands here.

```sh
Rscript run.R
Rscript run.R --export
```

The second command also exports the PNG to `maps/`.

## Prepare a background for your own endpoints

From this case directory, use a table with WGS84 `longitude` and `latitude`
columns. The report's `air_pairs$nodes` is an example. Use the same padding
and figure dimensions as the drawing so the cache covers the full canvas.

```r
nodes <- air_pairs$nodes
extent <- bdynets::traffic_map_extent(nodes, padding = 0.10)
coverage <- bdynets::traffic_map_extent(nodes, bounds = extent, width = 10, height = 6.9)
jsonlite::write_json(list(unname(coverage)), "extents.json", digits = NA)
```

Run the following from the same directory. The tool chooses a zoom, reuses
a covering cache when available, and downloads from OpenFreeMap when needed.

```sh
python3 -m pip install mapbox-vector-tile==2.2.0
python3 ../../bdynets/inst/scripts/acquire-osm.py extents.json basemap-cache --path-file background-path.txt
```

Pass the path to the drawing step in R. It can be reused for different
measurements on the same area. The report includes Census state lines in the basemap input.

```r
basemap_file <- readLines("background-path.txt", n = 1L)
background <- bdynets::traffic_map_base(basemap_file, extent)
```

Pass `background` as `basemap` to `bdynets::traffic_od_map()`. For Flow,
Speed or OD drawing objects, see the [standard input and basemap
guide](../../bdynets/inst/INPUT-FORMAT.md#prepare-an-openstreetmap-background).
