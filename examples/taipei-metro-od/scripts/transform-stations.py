"""Convert the supplied official TWD97 station points to a WGS84 table."""
import csv
import json
import re
import unicodedata
from collections import defaultdict
from pathlib import Path
from statistics import mean
from pyproj import Transformer

base = Path(__file__).resolve().parents[1] / 'data'
def key(name):
    name = unicodedata.normalize('NFKC', name).strip().replace('台', '臺')
    return name if name.endswith('車站') else name.rstrip('站')

features = json.loads((base / 'raw/taipei-official-stations.geojson').read_text())
assert features['crs']['properties']['name'] == 'EPSG:3826'
to_wgs84 = Transformer.from_crs(3826, 4326, always_xy=True)
points = defaultdict(list)
for feature in features['features']:
    points[key(feature['properties']['NAME'])].append(
        to_wgs84.transform(*feature['geometry']['coordinates']))
stations = {}
for name, group in points.items():
    lon, lat = zip(*group)
    if max(lon)-min(lon) < .003 and max(lat)-min(lat) < .003:
        stations[name] = (mean(lon), mean(lat), len(group), name)
for name in ('BL板橋', 'Y板橋', 'G大坪林', 'O景安', 'O頭前庄'):
    stations[name] = stations[re.sub('^[A-Z]+', '', name)]
stations['新店區公所'] = stations['新店市公所']
# TRTC-BL01 (WGS84), TDX rail station table, linked in data/README.md.
stations['頂埔'] = (121.4187, 24.9594, 1, 'TRTC-BL01')
with (base / 'station-locations.csv').open('w', encoding='utf-8', newline='') as out:
    writer = csv.writer(out)
    writer.writerow(['node_id', 'longitude', 'latitude', 'source_points', 'source_station'])
    for name, row in sorted(stations.items()):
        writer.writerow([name, *row])
