# Taipei Metro OD data

`raw/taipei-od-2025-09-01.csv.gz` retains all 269,892 records and the
header for September 1, 2025 in Taipei local time. The
21 supplied hourly slots cover 00:00, 01:00 and 05:00–23:00 in Taipei
local time. The six-station matrices retain observed zeros. Hours 02–04 have no rows.
The map RDS contains the top 20 positive cross-station pairs at 08:00 and 18:00.
[Taipei Metro hourly OD data](https://data.taipei/dataset/detail?id=63f31c7e-7fc3-418b-bd82-b95158755b4d).

| Original column | Meaning |
|---|---|
| Date (1) | Source calendar date |
| Hour (2) | Start of the hourly band, Taipei local time |
| Entry station (3) | Origin station or line-coded station identifier |
| Exit station (4) | Destination station or line-coded station identifier |
| Journeys (5) | Published count for that ordered station pair and hour |

`raw/taipei-official-stations.geojson` is the municipal station-point layer in
EPSG:3826. The local `station-locations.csv` is a WGS84 derivative with
the representative coordinate, the source station key and number of source
points used. Regenerate the derivative from the example directory with
`python3 scripts/transform-stations.py` after installing `pyproj`. The
report runs using the local coordinate table. The mapped OD table contains
122 station and line identifiers in Taipei and New Taipei.
The key 新店區公所 uses the municipal point 新店市公所. 頂埔 uses
[TDX station TRTC-BL01](https://bookdown.org/chiajungyeh/TDX_Guide/rail-data.html)
at 121.4187°E, 24.9594°N. The source_station field identifies each source.
[Taipei City station locations](https://data.taipei/dataset/detail?id=758e5ae0-e6ee-448b-81f5-316eb68a5ba7).

The offline OpenStreetMap background includes roads, water and place names
from OpenFreeMap vector tiles. Pass `data/basemap-cache/taipei-streets.geojson.gz`
directly to `basemap`. [OpenStreetMap contributors and licence](https://www.openstreetmap.org/copyright).
