# Barcelona area trip data

The [Spanish Ministry of Transport mobility study](https://www.transportes.gob.es/ministerio/proyectos-singulares/estudio-de-movilidad-con-big-data)
publishes [trip estimates for 17 September 2024](https://mitma-movilidad-v2.s3.eu-west-1.amazonaws.com/estudios_basicos/por-distritos/viajes/ficheros-diarios/2024-09/20240917_Viajes_distritos.csv.gz) from mobile network data. See the [methodology](https://cdn.transportes.gob.es/portal-web-transportes/ministerio/bigdata/a3_informe_metodologico_resumen_v3.pdf).

## Trip records

`raw/Barcelona-Area-OD-2024-09-17.csv.gz` is a pipe-delimited file
with 1,853,858 group records and 15 fields, including within-zone trips.
It covers all 24 local hours and 14 activity combinations. Missing OD cells
may reflect reporting thresholds. Keep NA and zone suffixes as supplied.

| Original field | Meaning |
|---|---|
| fecha | Local date in YYYYMMDD format |
| periodo | Starting hour in Europe/Madrid |
| origen | Origin zone ID, including leading zeros |
| destino | Destination zone ID |
| distancia | Trip distance band in kilometres |
| actividad_origen | Activity at origin |
| actividad_destino | Activity at destination |
| estudio_origen_posible | Possible study activity at origin |
| estudio_destino_posible | Possible study activity at destination |
| residencia | Residence area code |
| renta | Income band associated with the residence area |
| edad | Age group |
| sexo | Sex category |
| viajes | Estimated trips for the group, in decimal units |
| viajes_km | Total estimated trip kilometres for the group |

## Locations and drawing inputs

The `raw/District-Centroids.*` files are the [ministry centroid layer](https://mitma-movilidad-v2.s3.eu-west-1.amazonaws.com/?list-type=2&prefix=zonificacion/zonificacion_distritos/zonificacion_distritos_centroides)
in EPSG:25830. [Zone names](https://mitma-movilidad-v2.s3.eu-west-1.amazonaws.com/zonificacion/zonificacion_distritos/nombres_distritos.csv)
identify Barcelona city districts 0801901 through 0801910.
The local `zones.csv` gives node_id, longitude and latitude in WGS84.
The [coordinate script](../scripts/centroids.py) converts the ministry
points to WGS84 for the 139 study zones. The report reads this table directly.

`barcelona-od-frames.rds` contains the two prepared bdynets OD frames.
Rank decimal flows before rounding the displayed trip counts. The district
matrices use decimal estimates before the top-100 cut.
The [preparation code](../prepare.R) uses the full record set for both peaks.

`basemap-cache/barcelona-streets.geojson.gz` is the offline background
prepared by `bdynets::traffic_basemap()` for bounds
`c(1.92, 2.37, 41.25, 41.59)`. Roads, water and place names come from
[OpenStreetMap contributors](https://www.openstreetmap.org/copyright)
via [OpenFreeMap](https://openfreemap.org/).
