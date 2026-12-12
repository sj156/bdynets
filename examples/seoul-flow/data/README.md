# Seoul flow data inventory

The example covers Wednesday, September 16, 2026, in `Asia/Seoul` (UTC+09:00).
The TOPIS labels indicate start times. The workbook defines 08:00 as 08:00
through 09:00. Each value is the published count over one hour.

## Input files

Paths below are relative to this `data/` directory.

| Input | Publisher and scope |
|---|---|
| `raw/seoul-topis-2026-09.xlsx` | Seoul TOPIS, September 2026. Includes the count legend and a direction-specific station coordinate register |
| `raw/seoul-service-links.csv.gz` | Seoul TOPIS, 6,403 link IDs with road names and start/end node attributes |
| `raw/seoul-link-vertices.csv.gz` | Seoul TOPIS, official ordered geometry. These two road files are the published November 2026 snapshot |
| `basemap-cache/seoul-streets.geojson.gz` | OpenStreetMap via OpenFreeMap. Attribution is embedded in the file |
| [Source manifest](raw/source-manifest.csv) | Supplied source file identities, provider URLs, sizes and SHA-256 checksums |

[TOPIS hourly counts](https://topis.seoul.go.kr/refRoom/openRefRoom_2.do?tab=trafficvolDaily) · [Official link register](https://t-data.seoul.go.kr/dataprovide/trafficdataviewfile.do?data_id=1) · [Official vertex dataset](https://t-data.seoul.go.kr/dataprovide/trafficdataviewfile.do?data_id=2)

## Coverage and completeness

September 16 has 278 station-direction records across 139 locations before
checking completeness. Counts for all 24 hours and valid coordinates are
available for 268 directions across 135 station locations. All three maps
use the same **215 directional links** from 112 stations. This includes
35 city-centre links, 51 city-boundary links, 35 bridge links, 82 arterial
links and 12 urban-expressway links. Of the 215 links, 212 carry district
labels in the official register, across 24 districts.

Candidates use a matching road name, a line within 25 m in EPSG:5186, and
consistent direction evidence. The program compares the direction recorded
in the workbook with official cardinal endpoints, named local network
nodes or a pair of separately located carriageways. It excludes proposals
with competing lines too close to distinguish or with conflicting direction
assignments. The 15 m check keeps 192 of the same road IDs. The
generated `roads.csv` records the distance and
evidence for each selected link. The prepared `flow.csv`
gives all 24 hourly counts per link. The prepared `road-vertices.csv`
contains the 6,378 ordered WGS84 vertices. The prepared `source.rds` includes
the station-day, match and vertex tables used to build the Flow input.

Hangang Bridge uses station **C-09**. The northbound record is attached to
link **1190007600** and the southbound record to **1190007500**. Both contain
24 published vehicle counts. The northbound observations at 08:00, 14:00
and 18:00 are 2,683, 2,187 and 1,808. The corresponding southbound counts
are 2,130, 2,199 and 2,927.

## Fields

| Source | Field | Meaning |
|---|---|---|
| Workbook | `일자`, `요일`, `요일(2)` | Date, weekday and weekday/weekend grouping |
| Workbook | `지점번호`, `지점명` | TOPIS station ID and source site name |
| Workbook | `방향`, `구분` | Inbound or outbound and the traverse between named landmarks |
| Workbook | `0시` through `23시` | Counts in the hour starting at each label |
| Coordinate sheet | `검지기 유형`, `위도`, `경도`, `주소`, `유출입 방향` | Detector method, geographic coordinates, station address and direction description |
| Service-link register | `링크ID`, `시작노드ID`, `종료노드ID` | Official directional link ID and endpoint-node IDs |
| Service-link register | `시작노드명`, `종료노드명`, `도로명`, `권역코드명` | Endpoint names, official road name, and district label where present |
| Vertex register | `Vertex사용구분코드`, `Vertex순서` | Detailed or basic vertex set and vertex order along a link |
| Vertex register | `X좌표`, `Y좌표`, `TM_X좌표`, `TM_Y좌표` | Longitude, latitude, and projected coordinate columns from TOPIS |
| Prepared roads | `link_id`, `site`, `traffic_direction` | Official link ID, station ID and measured direction used for each link |
| Prepared roads | `match_method`, `distance_m`, `also_within_15m` | Direction evidence, offset to the line and whether the 15 m check retained the link |
| Prepared Flow | `road_id`, `time`, `flow` | Official link ID, hour start and published vehicle count |

The [prepared dictionary](data-dictionary.csv) documents
the derived Flow tables.
