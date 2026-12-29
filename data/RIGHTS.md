# Data sources and reuse

The small inputs stored alongside the papers support replication of the accompanying analyses. Credit the original providers and the relevant study. The R package license covers code and does not grant rights to third-party data. This review records the basis for including files and the limits we could identify.

## Paper replication inputs

| Project | Source and scope |
| --- | --- |
| [Divvy routes](../GLS-paper/applications/divvy/) and [station panel](../graphMoDE/applications/divvy/) | City of Chicago via [Divvy](https://divvybikes.com/system-data). The [agreement](https://divvybikes.com/data-license-agreement) permits source material in noncommercial analyses, reports and studies, and restricts standalone hosting. The route and station counts accompany the studies. Obtain individual trips from Divvy. |
| [Chicago burglaries](../GLS-paper/applications/chicago-crime/) | Clark and Dixon (2021), via [PNAR](https://cran.r-project.org/package=PNAR). The [pinned package](../GLS-paper/applications/chicago-crime/provenance/source.json) declares GPL version 2 or later. The original R objects, [license](../GLS-paper/applications/chicago-crime/provenance/PNAR-GPL-2.txt), source notes and [conversion code](../GLS-paper/applications/chicago-crime/scripts/prepare_data.R) accompany the study. No independent license for the underlying records was identified. |
| [Orange County and Bay Area PeMS](../GLS-paper/applications/pems/) | Counts derived from [Caltrans PeMS](https://dot.ca.gov/programs/traffic-operations/mpr/pems-source). [Caltrans conditions](https://dot.ca.gov/conditions-of-use) generally allow copying its own public information, subject to exceptions and third-party rights. We have not confirmed blanket permission for every component. The compact panels accompany the paper. The separate raw station, CHP and map bundles stay local. [Bay Area geometry](../GLS-paper/applications/pems/bay-area/README.md#sources) uses OpenStreetMap under ODbL. |

## Example assets

- **LargeST.** Xu Liu et al., [LargeST, NeurIPS 2023](https://github.com/liuxu77/LargeST#4-license--acknowledgement). The authors specify [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) for the benchmark. The California display snapshot selects July 31, 2019 and reformats observations for mapping. Keep attribution and indicate changes. Commercial use requires separate permission.
- **OpenStreetMap.** © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright). Map extracts are subject to [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). Retain attribution and applicable share-alike notices. See [Protomaps extraction notes](../examples/traffic-reference/largest/data/) for the LargeST backgrounds.
- **Metropolis.** The [City Traffic Benchmarks release](https://www.kaggle.com/datasets/mightyneghbor/city-traffic-benchmarks) supplies the observations. We could not establish redistribution permission for the version 4 files. The separate [simulated example](Metropolis-Scale%20Road%20Network%20Datasets/processed/) contains synthetic values.
- **Other local material.** Permission for the exact Beijing simulation and geometry, Paris map and PDF, incident annotations and historical map bundles was unclear. These files, selected rendered reports with source excerpts and the old Linux archive are excluded from the current tree. See the [local inventory](local-files.csv) and [setup guide](raw/).

[Copyright concerns and removal requests](../README.md#demo-data-and-removal-requests)
