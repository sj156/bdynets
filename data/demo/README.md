# Prepared demo inputs

For a quick R example, load a [Divvy station panel](../../graphMoDE/applications/divvy/input/panel.rds) or [Bay Area freeway panel](../../GLS-paper/applications/pems/bay-area/network225.rds). The [data guide](../README.md#prepared-study-inputs) gives dimensions and sample code. Study inputs stay alongside the scripts that use them.

[PeMS](pems/) contains two offline street layers used by the flow and speed maps. [Set up the case register and detector records locally](../raw/#pems-and-other-project-bundles). Running an example with `--export` writes cleaned outputs under its own `output/prepared-data/` directory.

For saved visualizations, see [Beijing](../Beijing%20Data/processed/), [LargeST](../LargeST%20Data/processed/) and [simulated Metropolis](../Metropolis-Scale%20Road%20Network%20Datasets/processed/).

[Copyright and removal requests](../../README.md#demo-data-and-removal-requests)

## Offline OSM graphs

Run [the R example](../osm.R) from the repository root with `jsonlite` installed. Choose a new output directory. The example reads the two [street layers](pems/) and the paper inputs already in Git. It needs no network access or raw detector files.

```sh
Rscript data/osm.R ~/bdynets-osm
```

Each region gets a PDF map and two CSV files. Use the directed links for modeling. Street crossings on the background map do not imply connections.

- **Bay Area** — [225 stations and 252 links](../../GLS-paper/applications/pems/bay-area/). Join the link and vertex files by `edge_id`. Follow increasing `position` from the source station to the destination. The endpoints are station snaps. Interior vertices carry OSM node IDs prefixed with `osm:`. The `ways` column lists traversed OSM ways in order. A way may span many vertices.
- **Orange County** — [184 stations and 254 links](../../GLS-paper/applications/pems/workstation/pems-orange-county-workdays.zip). Join each source and target to `segment_id` in the station file. Preserve station row order for the paper matrix, with targets in rows and sources in columns. The script verifies every matrix entry. The map draws straight connections because the archive records semicolon-separated way IDs without full road geometry. Negative node IDs denote local snap points.

Retain the map credits when reusing plots. Street layers come from OpenFreeMap and © OpenMapTiles. Map data © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright) under [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). See [data rights](../RIGHTS.md) for study-specific terms.
