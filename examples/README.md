# Worked examples

Start with the [synthetic network tutorial](shared-data/) to try the package without downloading observations. For model fitting, see the [prepared study panels](../data/). For provider terms, see the [public dataset index](https://github.com/sj156/transAI/blob/main/dataset-index/README.md).

[Local setup](../data/raw/) · [Prepared demos](../data/demo/) · [Copyright and removal requests](../README.md#demo-data-and-removal-requests)

## Mapping examples with local inputs

[Prepare the inputs](../data/raw/) first. Run each example from a repository checkout so it can reach the shared `data/` directory. PeMS flow and speed also share [report helpers](pems-common/).

To test the four examples below, install the package and the dependencies listed in each guide. From the repository root, run the following commands. Each command rebuilds its saved HTML report using local data.

```sh
Rscript examples/DivvyBike/run.R --offline
Rscript examples/metropolis/run.R --offline
Rscript examples/pems-flow/run.R --offline
Rscript examples/pems-speed/run.R --offline
```

| Example | Local inputs |
| --- | --- |
| [Chicago bike trips](DivvyBike/) | 1,950 original trip records from January 1, 2026. The preparation script cleans station names and identifies valid endpoints. |
| [Metropolis road counts](metropolis/) | A full road attributes file and 288 time rows of original volumes from October 18, 2024. The [simulated map](../data/Metropolis-Scale%20Road%20Network%20Datasets/processed/) is a separate example. |
| [PeMS flow](pems-flow/) | Original five-minute station files for four California districts on June 16, 2026, plus station metadata, incident records and map inputs. |
| [PeMS speed](pems-speed/) | The same original station day as [PeMS flow](pems-flow/), plus speed map references and incident records. |

## Reports with external inputs

Read the saved HTML locally to see the results. To rebuild a report, supply the files described in its input guide. A manifest lists files and sources, but does not contain the observations.

| Example | Saved report | Required files |
| --- | --- | --- |
| [BTS domestic flights](aviation/) | [HTML](aviation/network-research-report-aviation.html) | [Input guide](aviation/data/) |
| [Barcelona trips](barcelona-area-od/) | [HTML](barcelona-area-od/barcelona-area-od-report.html) | [Input guide](barcelona-area-od/data/) |
| [Beijing traffic simulation](beijing/) | Local report | [Input guide](beijing/data/) |
| [Electricity interchange](electricity/) | [HTML](electricity/network-research-report-electricity.html) | [Input guide](electricity/data/) |
| [Hong Kong road speeds](hong-kong-speed/) | [HTML](hong-kong-speed/hong-kong-speed-report.html) | [Input guide](hong-kong-speed/data/) |
| [Job transitions](jobs/) | [HTML](jobs/network-research-report-jobs.html) | [Input guide](jobs/data/) |
| [NYC yellow taxi trips](nyc-taxi-od/) | [HTML](nyc-taxi-od/nyc-taxi-od-report.html) | [Input guide](nyc-taxi-od/data/) |
| [Seoul traffic counts](seoul-flow/) | [HTML](seoul-flow/seoul-flow-report.html) | [Input guide](seoul-flow/data/) |
| [Taipei Metro journeys](taipei-metro-od/) | [HTML](taipei-metro-od/taipei-metro-od-report.html) | [Input guide](taipei-metro-od/data/) |
| [Washington ferry ridership](washington-state-ferries/) | [HTML](washington-state-ferries/washington-state-ferries-report.html) | [Input guide](washington-state-ferries/data/) |

## Archived maps

[Beijing](traffic-reference/beijing/) · [LargeST](traffic-reference/largest/) · [Simulated Metropolis](traffic-reference/metropolis/)

These saved reports use an earlier plotting interface. The current package does not export `read_traffic_data()` or `traffic_figures()`.

[Repository home](../)
