# Hong Kong road speed data

All source speed and geometry files come from the Hong Kong Transport
Department. The [source manifest](raw/source-manifest.csv) records the
data sources and supplied file hashes.

## Input files

Paths below are relative to this `data/` directory.

| File | Grain and coverage |
|---|---|
| `raw/irnAvgSpeed-2026-11-16.zip` | 703 XML road-speed snapshots for Monday, 16 November 2026. |
| `raw/irnAvgSpeed-2026-11-22.zip` | 691 XML road-speed snapshots for Sunday, 22 November 2026. |
| `raw/CENTERLINE.kmz` | KML road centerlines for the Victoria Harbour study area, with road identifiers, names, travel directions and ordered coordinates. |
| `basemap-cache/hong-kong-centerlines.geojson.gz` | Offline OpenStreetMap context via OpenFreeMap with roads, water and place labels. |

## Fields used in preparation

| Field | Meaning |
|---|---|
| `snapshot_id` | Key assigned by the reader to join each observation to its snapshot. |
| `date`, `time` | Original observation clock in the XML, interpreted as `Asia/Hong_Kong`. |
| `irn_version` | Road network version reported by the snapshot. |
| `source_archive`, `source_member` | Supplied ZIP filename and the XML file path within it. |
| `segment_id`, `ROUTE_ID` | Observation and centerline identifiers used for the join. |
| `speed` | Original segment speed, in km/h. |
| `valid` | A `Y` reading qualifies for aggregation. The source can report positive speed values with `N`, and those readings do not enter the median. |
| `STREET_ENAME` | English street name from the official centerline. |
| `TRAVEL_DIRECTION` | Original official road-travel direction code. |
| `vertex`, `longitude`, `latitude` | Vertex order and WGS84 coordinates in decimal degrees, rounded to seven decimal places when read. |

## Prepared hours

The writer creates 24 hourly starts for each date. For each road and hour,
`valid_snapshots` counts the received `Y` readings, and
`received_snapshots` is the number of distinct received snapshots in that
hour. The median is available at or above 80% of received snapshots when
there is a valid value. Hours use inclusive starts and exclusive ends.

The supplied centerlines cover the Victoria Harbour study area
(114.13–114.25°E and 22.275–22.34°N). The fixed 1,365-road comparison set qualifies at 08:00
on both dates. Corridor membership uses exact road names from the selected
network: Cross Harbour Tunnel (12 segments), Eastern Harbour Crossing (14),
and Island Eastern Corridor (70). The trend is the arithmetic mean of
available hourly road medians within each corridor.

The [prepared data dictionary](data-dictionary.csv) describes the Speed tables.

[Official speeds](https://data.gov.hk/sc-data/dataset/hk-td-sm_4-traffic-data-strategic-major-roads) ·
[Speed data dictionary](https://static.data.gov.hk/td/traffic-data-strategic-major-roads/dataspec/dataspec-traffic-data-strategic-major-roads.pdf) ·
[Official centerlines](https://data.gov.hk/en-data/dataset/hk-td-tis_15-road-network-v2/resource/5688ce09-ae08-417e-889d-18185aa3afe6) ·
[Road Network data dictionary](https://static.data.gov.hk/td/road-network/dataspec/rdnet_dataspec.pdf)
