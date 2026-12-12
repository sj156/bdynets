# BTS T-100 domestic flight data

## Input files

Paths below are relative to this `data/` directory.

| File | Contents |
|---|---|
| `aviation/observations.csv` | BTS T-100 domestic segment totals for July 2025, covering the eight highest-volume JFK departures to airports in the contiguous United States. |
| `aviation/nodes.csv` | Nine airports joined by airport code to FAA/BTS National Transportation Atlas Database coordinates. |
| `us-states.geojson.gz` | Contiguous U.S. states and DC from the 2025 Census cartographic boundary files at 1:20,000,000. |
| `basemap-cache/openfreemap-5-aef4facfc7e0c390.geojson.gz` | Local OpenStreetMap roads, water and labels from OpenFreeMap. |

Publisher URLs and sample selection are recorded in the [source manifest](source-manifest.csv).

## Fields

| Field | Meaning |
|---|---|
| `time` | First day of the observation month, representing the July aggregate. |
| `edge_id`, `origin`, `destination` | Directed route ID and its two T-100 airport IDs. |
| `departures_performed`, `departures_scheduled` | Counts of actual and scheduled departures. The figure uses actual departures. |
| `passengers`, `seats`, `freight_lb`, `mail_lb` | Route totals for passengers, seats, freight and mail. Freight and mail are in pounds. |
| `source_rows` | Number of source records in the route total. |
| `node_id`, `airport_code`, `city`, `state`, `label` | T-100 airport ID and attributes for lookup and display. |
| `x`, `y` | WGS84 longitude and latitude in decimal degrees. |
