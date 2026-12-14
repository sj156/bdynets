"""Regenerate the study area table from the supplied ministry point layer."""
import csv
import shapefile
from pyproj import Transformer
tr = Transformer.from_crs(25830, 4326, always_xy=True)
rows = []
with shapefile.Reader("data/raw/District-Centroids.shp") as points:
    for item in points.iterShapeRecords():
        key = item.record[0]
        x, y = tr.transform(*item.shape.points[0])
        if key.startswith("08") and 1.93 < x < 2.36 and 41.27 < y < 41.57:
            rows.append((key, x, y))
with open("data/zones.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["node_id", "longitude", "latitude"])
    writer.writerows(rows)
