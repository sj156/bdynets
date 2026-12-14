# Census job-to-job flow data

## Input files

Paths below are relative to this `data/` directory.

| File | Contents |
|---|---|
| `jobs/observations.csv` | Census LEHD Job-to-Job Flows origin–destination estimates for 2024 Q3, covering the eight largest California outbound pairs and their reverse directions. |
| `jobs/nodes.csv` | Nine states joined by two-digit FIPS codes to Census Gazetteer representative points. |
| `us-states.geojson.gz` | Contiguous U.S. states and DC from the 2025 Census cartographic boundary files at 1:20,000,000. |
| `basemap-cache/openfreemap-5-a322e65bfae20380.geojson.gz` | Local OpenStreetMap roads, water and labels from OpenFreeMap. |

Publisher URLs and sample selection are recorded in the [source manifest](source-manifest.csv).

## Fields used in the report

| Field | Meaning |
|---|---|
| `time`, `year`, `quarter` | Quarter label and numeric year and quarter. The OD frame runs from 1 July 2024 to the start of 1 October 2024 UTC. |
| `edge_id`, `origin`, `destination` | Directed state pair ID and the former and new workplace state FIPS codes. Read FIPS codes as text to preserve leading zeroes. |
| `EE`, `AQHire` | Published estimates for moves with continuous employment and hires after a brief period of nonemployment. |
| `sEE`, `sAQHire` | Status flags for the two component estimates. |
| `job_to_job_total` | Sum of `EE` and `AQHire` where both estimates are published. |
| `node_id`, `state_code`, `state_name`, `label` | State FIPS code and attributes for lookup and display. |
| `x`, `y` | WGS84 longitude and latitude of the Gazetteer representative point. |
