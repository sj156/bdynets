# PeMS Speed source files

| Supplied file or directory | Purpose in this example |
| --- | --- |
| [Station measurements](../../../data/raw/pems/source-manifest.csv) | The original-format daily station files for districts 04, 07, 08 and 12. A row gives its five-minute clock in column 1 and detector ID in column 2. The example reads mph in column 12, including D04 for the San Francisco Bay Area. |
| `d04_text_meta_2026_04_08.txt` (local) | The complete dated D04 station table supplies detector IDs, coordinates, freeway numbers and directions for road geometry. |
| `case-register.rds` (local) | Settings for 16 June 2026. The register records the LA travel-order choices, 2,203 directed D04 pairs, two region bounds, 52 event category mappings and 24 source-hour starts. The `origin` field identifies the source settings and their SHA-256. The report reads this reference as part of its source setup. |
| [Freeway geometry and indexes](../../../data/raw/pems/source-manifest.csv) | The project map HTML supplies the LA road vertices and detector IDs. The June speed manifest identifies active positions. The speed HTML supplies the LA detector mapping. The supplied-file manifest lists the paths in this example. |
| [Earlier speed map](../../../data/raw/pems/source-manifest.csv) | The older LA speed-map reference identifies the detector subset used by the published LA speed method. |
| `snapshot_d04_2026-04-08.csv` (local) | The dated D04 station-map reference identifies the selected stations used in the Bay Area analysis. |
| [CHP incidents](../../../data/raw/pems/source-manifest.csv) | Original-format incident starts and messages for the selected date and districts. The map uses reported incident start locations and clocks. |
| `events.csv` (local) | The supplied English descriptions for LA join CHP incident IDs. |
| [Offline street layers](../../../data/demo/pems/) | Two independent, attributed OpenStreetMap vector layers covering the full regional map extents. The [example README](../README.md#prepare-a-background-for-another-extent) links to the background preparation steps. |

The [shared manifest](../../../data/raw/pems/source-manifest.csv) records the filenames, roles and checksums for both examples. See the [original sources](original-sources.csv) for provenance.
