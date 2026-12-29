# Beijing figure reproduction

The original snapshot and rendered report are local files. See [input setup](../../../data/raw/).

`beijing-traffic-maps.html` (local) · [All examples](../../)

The [saved snapshot](../../../data/Beijing%20Data/processed/) contains 288 five-minute frames extracted from a traffic map.

## Archived workflow

The commands below require an earlier version of `bdynets` with `read_traffic_data()` and `traffic_figures()`. The current package does not export those functions. Run from the repository root only with a compatible version.

```sh
Rscript examples/traffic-reference/beijing/run.R "data/Beijing Data/processed/beijing-visualization.json.gz" new-beijing-figures
Rscript -e 'rmarkdown::render("examples/traffic-reference/beijing/beijing-traffic-maps.Rmd")'
```
