# Network data examples

The HTML reports show how each example prepares its source data and draws
maps or network figures. To reproduce one, [install `bdynets`](../bdynets/README.md#installation),
follow the case’s README and run the commands from its directory. Restore
the inputs for Beijing, Seoul, Hong Kong, NYC Yellow Taxi, aviation, electricity
and jobs from the [example-data bundle](DATA-SOURCES.md#restore-the-example-data).

## Road traffic and trips

| Case | Report | Source and commands | Figures | Prepared period |
|---|---|---|---|---|
| Beijing Flow | [HTML](beijing/beijing-traffic-report.html) · [R Markdown](beijing/beijing-traffic-report.Rmd) | [README](beijing/README.md) · [Data guide](beijing/data/README.md) · [Prepare](beijing/prepare.R) · [Render](beijing/run.R) | [08:00 map](beijing/maps/beijing-flow.png) | 36 five-minute road entry-rate frames across three windows |
| Seoul Flow | [HTML](seoul-flow/seoul-flow-report.html) · [R Markdown](seoul-flow/seoul-flow-report.Rmd) | [README](seoul-flow/README.md) · [Data guide](seoul-flow/data/README.md) · [Prepare](seoul-flow/prepare.R) · [Render](seoul-flow/run.R) | [08:00](seoul-flow/maps/seoul-flow-0800.png) · [14:00](seoul-flow/maps/seoul-flow-1400.png) · [18:00](seoul-flow/maps/seoul-flow-1800.png) · [Hangang Bridge](seoul-flow/maps/seoul-hangang-flow.png) | 24 hourly counts per directional link on 16 September 2026 |
| Hong Kong Speed | [HTML](hong-kong-speed/hong-kong-speed-report.html) · [R Markdown](hong-kong-speed/hong-kong-speed-report.Rmd) | [README](hong-kong-speed/README.md) · [Data guide](hong-kong-speed/data/README.md) · [Prepare](hong-kong-speed/prepare.R) · [Render](hong-kong-speed/run.R) | [Monday](hong-kong-speed/maps/hong-kong-speed-monday.png) · [Sunday](hong-kong-speed/maps/hong-kong-speed-sunday.png) · [Corridor curves](hong-kong-speed/maps/hong-kong-corridor-speed.png) | 48 hourly speed frames for 16 and 22 November 2026 |
| NYC Yellow Taxi OD | [HTML](nyc-taxi-od/nyc-taxi-od-report.html) · [R Markdown](nyc-taxi-od/nyc-taxi-od-report.Rmd) | [README](nyc-taxi-od/README.md) · [Data guide](nyc-taxi-od/data/README.md) · [Prepare](nyc-taxi-od/prepare.R) · [Render](nyc-taxi-od/run.R) | [Morning](nyc-taxi-od/maps/nyc-od-morning.png) · [Evening](nyc-taxi-od/maps/nyc-od-evening.png) · [Direction chart](nyc-taxi-od/maps/nyc-od-directions.png) | 07:00–10:00 and 16:00–19:00 on 14 January 2026 |
| PeMS Flow | [HTML](pems-flow/pems-flow-report.html) · [R Markdown](pems-flow/pems-flow-report.Rmd) | [README](pems-flow/README.md) · [Data](pems-flow/data/README.md) · [Prepare](pems-flow/prepare.R) · [Render](pems-flow/run.R) | [Los Angeles](pems-flow/maps/pems-flow-los-angeles.png) · [Bay Area](pems-flow/maps/pems-flow-bay-area.png) | 24 hourly flow frames with CHP incident starts |
| PeMS Speed | [HTML](pems-speed/pems-speed-report.html) · [R Markdown](pems-speed/pems-speed-report.Rmd) | [README](pems-speed/README.md) · [Data](pems-speed/data/README.md) · [Prepare](pems-speed/prepare.R) · [Render](pems-speed/run.R) | [Los Angeles](pems-speed/maps/pems-speed-los-angeles.png) · [Bay Area](pems-speed/maps/pems-speed-bay-area.png) | 24 hourly speed frames in mph with CHP incident starts |
| City-traffic-M Flow | [HTML](metropolis/metropolis-traffic-report.html) · [R Markdown](metropolis/metropolis-traffic-report.Rmd) | [README](metropolis/README.md) · [Data](metropolis/data/) · [Prepare](metropolis/prepare.R) · [Render](metropolis/run.R) | [Yekaterinburg](metropolis/maps/metropolis-flow.png) | 96 quarter-hour road volume frames |
| DivvyBike OD | [HTML](DivvyBike/divvy-od-report.html) · [R Markdown](DivvyBike/divvy-od-report.Rmd) | [README](DivvyBike/README.md) · [Data](DivvyBike/data/) · [Prepare](DivvyBike/prepare.R) · [Render](DivvyBike/run.R) | [Chicago, 00:00–03:00](DivvyBike/maps/divvy-od.png) | 8 three-hour windows of directed departures between station groups |

The `plot_time` parameter and the clock argument to `run.R` choose the worked
frame. See each README for its effect on the figures. With `Rscript run.R --export`,
these reports save the prepared series in `output/prepared-data/` and copy
their figure PNGs to `output/maps/`.

## Aviation, electricity and jobs

| Case | Report | Source and commands | Figures | Period |
|---|---|---|---|---|
| BTS T-100 domestic flights | [HTML](aviation/network-research-report-aviation.html) · [R Markdown](aviation/network-research-report-aviation.Rmd) | [README](aviation/README.md) · [Data guide](aviation/data/README.md) · [Render](aviation/run.R) | [JFK departures](aviation/maps/bts-t100-jfk.png) | July 2025 |
| EIA-930 electricity interchange | [HTML](electricity/network-research-report-electricity.html) · [R Markdown](electricity/network-research-report-electricity.Rmd) | [README](electricity/README.md) · [Data guide](electricity/data/README.md) · [Render](electricity/run.R) | [06:00 UTC](electricity/maps/eia930-0600-utc.png) · [18:00 UTC](electricity/maps/eia930-1800-utc.png) · [24-hour series](electricity/maps/eia930-ontario-new-york.png) | 24 hour endings on 15 July 2025 (UTC) |
| Census job-to-job flows | [HTML](jobs/network-research-report-jobs.html) · [R Markdown](jobs/network-research-report-jobs.Rmd) | [README](jobs/README.md) · [Data guide](jobs/data/README.md) · [Render](jobs/run.R) | [California outbound moves](jobs/maps/j2jod-california.png) | 2024 Q3 |

These reports build edge panels from node and observation tables. Run
`Rscript run.R --export` to refresh their PNGs in `maps/`.
The [input guide](INPUT-FORMAT.md) links the plotting examples to their package
interfaces. The [source index](DATA-SOURCES.md) lists source manifests and
case coverage.

The repository also keeps its earlier figures and scripts in
[traffic-reference](traffic-reference/). Reproducing those archived scripts
requires the package version used to create them.
