# Demo data and saved maps

Use the study inputs below to fit models. These compact files are replication materials for the papers. See [source attribution and terms](RIGHTS.md) and [separate mapping inputs](raw/). For source downloads and terms, see the [public dataset index](https://github.com/sj156/transAI/blob/main/dataset-index/README.md).

[Copyright and removal requests](../README.md#demo-data-and-removal-requests)

## Prepared study inputs

| Study | Included in the checkout | Guide |
| --- | --- | --- |
| Chicago bicycle stations | [Hourly counts and graph](../graphMoDE/applications/divvy/input/panel.rds) for 100 stations over 744 hours | [graphMoDE](../graphMoDE/applications/divvy/) |
| Chicago bicycle routes | [Weekday counts](../GLS-paper/applications/divvy/workstation/divvy-24-od-202511-202610-workdays.zip) on 24 routes | [GLS Divvy](../GLS-paper/applications/divvy/study/) |
| Chicago burglaries, 2017 | [Monthly counts and graph](../GLS-paper/applications/chicago-workstations/data/large.rds) for 552 groups over 72 months | [Matched GLS and RE-GLS](../GLS-paper/applications/chicago-workstations/) |
| Chicago burglaries, 2015 | [Monthly counts and adjacency](../GLS-paper/applications/chicago-crime/data/) for 552 groups over 72 months | [GLS Chicago](../GLS-paper/applications/chicago-crime/study/) |
| Orange County freeways | [Workday counts and network](../GLS-paper/applications/pems/workstation/pems-orange-county-workdays.zip) for 184 detectors | [GLS PeMS](../GLS-paper/applications/pems/study/) |
| Bay Area freeways | [15-minute panel](../GLS-paper/applications/pems/bay-area/network225.rds) for 225 groups over 960 time steps | [Construction and screening](../GLS-paper/applications/pems/bay-area/) |

Inspect two panels in base R from the repository root.

```r
bikes <- readRDS("graphMoDE/applications/divvy/input/panel.rds")
roads <- readRDS("GLS-paper/applications/pems/bay-area/network225.rds")
dim(bikes$Y)       # 100 stations x 744 hours
dim(roads$values)  # 960 time steps x 225 groups
```

## Mapping resources

| Folder | Contents |
| --- | --- |
| [Beijing](Beijing%20Data/) | [Snapshot notes](Beijing%20Data/processed/) and processing scripts. The source visualization stays local. |
| Divvy | Local exploratory PDF and multiscale HTML map |
| [LargeST](LargeST%20Data/) | [Saved visualization data](LargeST%20Data/processed/) for California traffic on July 31, 2019 |
| [Metropolis](Metropolis-Scale%20Road%20Network%20Datasets/) | [Simulated example](Metropolis-Scale%20Road%20Network%20Datasets/processed/) with 142 segments and 96 frames. The original map lacks its companion JavaScript file. |
| Paris | Local detector map and 2023 documentation |
| PeMS | Local ZIP with offline maps and local flow and speed data |

The [mapping examples](../examples/) read trip records, road observations and freeway files from local storage. Check the provider’s terms before reusing or sharing any data.

[Repository home](../)
