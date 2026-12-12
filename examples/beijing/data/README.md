# Beijing simulated entry flow data

## Input files

Paths below are relative to this `data/` directory.

| File | Contents |
|---|---|
| `raw/output_LinkTDMOE.csv` | 378,000 observations for 2,100 directed road pairs on simulation day 10. The 22 original fields cover 08:00–08:59, 14:00–14:59 and 18:00–18:59. |
| `raw/saturation_dynamic_leaflet_osm_osmgeom.html` | Project road network stored as a GeoJSON FeatureCollection in the JavaScript `const network` assignment. |
| `basemap-cache/beijing.geojson` | Local OpenStreetMap context from OpenFreeMap, with streets, water and place names. |

The source records and road geometry came from the simulator project.
The source manifest lists their byte sizes and SHA-256 checksums.
[Source manifest](raw/source-manifest.csv) · [Source register](original-sources.csv)

## Fields used in preparation

| File | Field | Meaning |
|---|---|---|
| Simulator CSV | `link_id_from_to` | Directed node pair, matched to the geometry’s `edge_id`. |
| Simulator CSV | `day_no`, `timestamp_in_min` | Simulation day and minutes since simulation midnight. |
| Simulator CSV | `link_volume_in_veh_per_hour_for_all_lanes` | Entry rate in vehicles per hour across all lanes, recorded once a minute. |
| Geometry HTML | `edge_index`, `edge_id` | Mapped road ID and directed node pair, respectively. |
| Geometry HTML | `from_node_id`, `to_node_id`, `lanes` | Directed endpoints and number of lanes. |
| Geometry HTML | `geometry.coordinates` | Ordered longitude–latitude pairs along each road. |

Preparation takes the mean of the five observed rates in each five-minute
interval and retains the rate unit of vehicles per hour.
