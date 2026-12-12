# NYC Yellow Taxi OD data

## Input files

Paths below are relative to this `data/` directory.

| File | Contents |
|---|---|
| `raw/yellow_tripdata_2026-01.parquet` | NYC TLC Yellow Taxi Trip Records with 130,024 pickups on January 14, 2026. The 20-column Parquet includes the three fields listed below. |
| `raw/taxi_zone_lookup.csv` | Official TLC lookup for Zone ID, borough, name and service zone. |
| `raw/taxi_zones.zip` | Official TLC Taxi Zone Shapefile in ZIP format. |
| `basemap-cache/nyc-tlc-zones.geojson.gz` | Offline OpenStreetMap context via OpenFreeMap with TLC zone boundaries and map labels. |
| [source-manifest.csv](raw/source-manifest.csv) | Source URLs, scope and SHA-256 checksums. |

| Source field | Meaning |
|---|---|
| `tpep_pickup_datetime` | Local pickup timestamp. The example interprets it in `America/New_York`. |
| `PULocationID` | TLC Taxi Zone ID at pickup. |
| `DOLocationID` | TLC Taxi Zone ID at drop-off. |

The filter keeps airport IDs 132 and 138 paired with Midtown IDs 161, 162,
164 and 230 in either direction. The windows use their local start time
inclusively and end time exclusively. Each retained row counts as one trip.

| Derived table | Grain and fields |
|---|---|
| `nodes.csv` | One row per zone. `node_id` is the TLC ID, `zone` is the official name, `short_name` is a display name, and `longitude` and `latitude` locate the representative point. |
| `selected_trips.csv` | One row per retained pickup with `window`, the one-based `source_row` in the supplied Parquet, and the three source columns. |
| `routes.csv` | One row per window and directed OD pair. `flow` counts trips. The endpoint ID, zone name and coordinates describe each side of the arrow. |
| `directions.csv` | One row per window, airport and direction. `trips` is the sum of qualifying routes. |
| `windows.csv` | Local window bounds, all source pickups in each window, selected pickups and distinct directed pairs. |

The `prepared-data/zones/` directory contains the all-day zone-level OD
tables and their [field dictionary](data-dictionary.csv).
The CSV stores pickup instants as Unix seconds. The RDS preserves the
timestamp type and New York timezone.

The [TLC data portal](https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page)
publishes the source records and zone downloads. The
[Yellow Taxi data dictionary](https://www.nyc.gov/assets/tlc/downloads/pdf/data_dictionary_trip_records_yellow.pdf)
defines the original schema.
