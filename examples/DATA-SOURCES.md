# Example data sources

## Restore the example data

The input data and offline map caches for the eleven examples in the
[example index](README.md) are in `examples/<case>/data/` on
`SANDISK USB`. The six original data archives each have a separate
folder at the root of the drive, with their own `metadata.html`.

From the repository root on macOS, copy the inputs into each matching local
`examples/<case>/data/` directory, keeping the subdirectory layout. Run a
single iteration for one case, or copy all eleven as shown below. The
command uses the manifests and guides already in the checkout.

```sh
bundle="/Volumes/SANDISK USB/examples"
for case_name in beijing seoul-flow hong-kong-speed nyc-taxi-od aviation electricity jobs pems-flow pems-speed metropolis DivvyBike; do
  rsync -rt --exclude='._*' --exclude='.DS_Store' \
    --exclude='README.md' --exclude='source-manifest.csv' --exclude='original-sources.csv' \
    "$bundle/$case_name/data/" "examples/$case_name/data/" || break
done
```

After copying the inputs, follow the case’s README for its dependencies,
preparation commands and rendering options. Inputs for the three archived
reproduction cases are under `examples/traffic-reference/` on the USB drive.
The shared-data demonstration generates its inputs in R.

## Case inventories

| Case | What the supplied source contains | Case inventory |
| --- | --- | --- |
| Beijing | The reduced simulator CSV contains 378,000 minute observations with all 22 source fields for 2,100 directed road pairs on simulation day 10. It covers 08:00–08:59, 14:00–14:59 and 18:00–18:59. The project HTML supplies road geometry. Redistribution permission for project-supplied records is undocumented. | [Data guide](beijing/data/README.md) · [Source manifest](beijing/data/raw/source-manifest.csv) |
| Seoul | September 2026 TOPIS counts, directional station coordinates and November 2026 service-link geometry. The report maps 215 matched directional links on 16 September. | [Data guide](seoul-flow/data/README.md) · [Source manifest](seoul-flow/data/raw/source-manifest.csv) |
| Hong Kong | Strategic road-speed snapshots for 16 and 22 November 2026, plus Transport Department road centerlines around Victoria Harbour. | [Data guide](hong-kong-speed/data/README.md) · [Source manifest](hong-kong-speed/data/raw/source-manifest.csv) |
| NYC Yellow Taxi | 130,024 pickups from 14 January 2026 in a 20-column TLC Parquet, with the official taxi-zone lookup and polygons. | [Data guide](nyc-taxi-od/data/README.md) · [Source manifest](nyc-taxi-od/data/raw/source-manifest.csv) |
| Aviation | July 2025 BTS domestic segments for the eight highest-volume JFK departure routes in the contiguous United States, with airport points and geographic context. | [Data guide](aviation/data/README.md) · [Source manifest](aviation/data/source-manifest.csv) |
| Electricity | EIA-930 signed interchange measurements for nine pairs across seven balancing areas on 15 July 2025 (UTC hour endings). | [Data guide](electricity/data/README.md) · [Source manifest](electricity/data/source-manifest.csv) |
| Jobs | 2024 Q3 Census LEHD Job-to-Job Flows for eight California outbound pairs and their reverse directions, with Census state representative points and geographic context. | [Data guide](jobs/data/README.md) · [Source manifest](jobs/data/source-manifest.csv) |
| PeMS Flow | Sampled detector and CHP records for 16 June 2026, plus dated project references and a case register for Los Angeles and the Bay Area. Archival access requires a Caltrans account. Redistribution rights for the project-enriched bundle are unverified. | [Source file guide](pems-flow/data/README.md) · [Source manifest](pems-flow/data/raw/source-manifest.csv) |
| PeMS Speed | The source detector speeds and incident starts for the same day, with this example’s own road and detector references. The same access and redistribution conditions apply. | [Source file guide](pems-speed/data/README.md) · [Source manifest](pems-speed/data/raw/source-manifest.csv) |
| City-traffic-M | Original-format Parquet samples for the selected Yekaterinburg roads. The example uses the complete day of volume observations for 18 October 2024. The source leaves the physical volume unit and timezone unspecified. | [Source manifest](metropolis/data/raw/source-manifest.csv) · [Report](metropolis/metropolis-traffic-report.html) |
| Divvy | The 1 January 2026 Chicago departure sample contains 1,950 rows and 13 source columns. Reuse is governed by the [Divvy data license](https://divvybikes.com/data-license-agreement). | [Source manifest](DivvyBike/data/raw/source-manifest.csv) · [Report](DivvyBike/divvy-od-report.html) |

The local map caches supply attributed OpenStreetMap context from OpenFreeMap.
