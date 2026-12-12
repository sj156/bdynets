# EIA-930 electricity interchange data

## Input files

Paths below are relative to this `data/` directory.

| File | Contents |
|---|---|
| `electricity/observations.csv` | EIA-930 signed interchange measurements for nine pairs across the 24 UTC hour endings labelled 15 July 2025. |
| `electricity/nodes.csv` | Seven balancing areas with schematic coordinates. |

Publisher URLs and sample selection are recorded in the [source manifest](source-manifest.csv).

## Fields

| Field | Meaning |
|---|---|
| `time` | UTC end-of-hour timestamp. |
| `edge_id`, `origin`, `destination` | Pair ID and balancing-area codes in the pair’s reference direction. |
| `origin_report_mw`, `destination_report_mw` | Values in MW in each reporting area’s own direction. |
| `interchange_mw` | Origin report when present and negated destination report otherwise. Positive values follow the reference direction. |
| `report_residual_mw` | Sum of the two reports when both are available. |
| `reporting_side` | Reporting side used for the displayed measurement. |
| `origin_source_rows`, `destination_source_rows`, `origin_numeric_rows`, `destination_numeric_rows` | Record and numeric-value counts for each reporting side. |
| `origin_conflict`, `destination_conflict` | Flags for conflicting measurements on each reporting side. |
| `node_id`, `region`, `label` | Balancing-area ID, regional code and display label. |
| `x`, `y` | Schematic positions used to lay out the network. |
