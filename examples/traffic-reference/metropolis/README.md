# Metropolis figure tutorial

[Saved HTML report](metropolis-traffic-maps.html) · [All examples](../../)

The [simulated input](../../../data/Metropolis-Scale%20Road%20Network%20Datasets/processed/) contains 142 segments and 96 frames. For a real source sample, see the [Metropolis example](../../metropolis/).

## Archived workflow

The commands below require an earlier version of `bdynets` with `read_traffic_data()` and `traffic_figures()`. The current package does not export those functions. Run from the repository root only with a compatible version.

```sh
Rscript examples/traffic-reference/metropolis/run.R "data/Metropolis-Scale Road Network Datasets/processed/metropolis-simulated.json.gz" new-metropolis-figures
Rscript -e 'rmarkdown::render("examples/traffic-reference/metropolis/metropolis-traffic-maps.Rmd")'
```
