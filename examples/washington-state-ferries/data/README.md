# Washington State Ferries data

The original WSDOT Rider Segment PDFs in `raw/` cover
2026 Q1 (January–March), Q2 (April–June) and Q3 (July–September).
`wsdot-quarterly-riders.csv` contains selected columns with quarter,
segment and PDF page reference. The PDF rows can be re-extracted on macOS
with `python3 scripts/extract-ridership.py`, which calls Swift and PDFKit.
The report runs using the local CSV.
[WSDOT quarterly and annual ridership data](https://wsdot.wa.gov/travel/washington-state-ferries/about-us/ferries-accountability-and-service-data/ridership-data).

| Field | Meaning |
|---|---|
| `quarter` | Calendar quarter stated in the report |
| `segment` | WSDOT reporting segment, subtotal or system label |
| `source_page` | One-based PDF page number |
| `total_riders` | WSDOT published count used by the Flow map |
| `vehicles_subtotal`, `passengers_subtotal` | Official components that sum to Total Riders in the selected tables |

`raw/bts-washington-ferry-routes.geojson` contains the 42 official BTS
Washington State Ferries LineStrings for data year 2019. The crosswalk
matches 13 named terminal pairs to one published path per pair. It records
the BTS segment and endpoint IDs for all matches. The 2019 geometry provides
geographic context for the 2026 totals. WSDOT's grouped inter-island row is
included in completeness checks and omitted from the map. The matched
segments account for 99.5%–99.6% of the WSDOT quarterly system totals.
[Bureau of Transportation Statistics ferry route layer](https://services.arcgis.com/xOi1kZaI0eWDREZv/arcgis/rest/services/NTAD_Ferry_Routes/FeatureServer/0).

The offline OpenStreetMap background includes roads, water and place names
from OpenFreeMap vector tiles. Pass `data/basemap-cache/puget-sound.geojson.gz`
directly to `basemap`. [OpenStreetMap contributors and licence](https://www.openstreetmap.org/copyright).
