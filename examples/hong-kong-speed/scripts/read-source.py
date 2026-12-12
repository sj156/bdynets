"""Read the Hong Kong speed ZIPs and centerline KMZ into tables for R."""
import argparse
import csv
from html import unescape
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile


KML = "{http://www.opengis.net/kml/2.2}"
FIELDS = re.compile(r"<tr(?: [^>]*)?>\s*<td>([A-Z][A-Za-z_]+)</td>\s*<td>(.*?)</td>", re.S)


def read_centerlines(path):
    roads = {}
    with ZipFile(path) as archive, archive.open("doc.kml") as stream:
        centerlines = ET.parse(stream)
    for node in centerlines.iter(KML + "Placemark"):
        fields = {key: unescape(value.strip()) for key, value in FIELDS.findall(
            node.findtext(KML + "description", ""))}
        coordinates = node.findtext(".//" + KML + "coordinates").split()
        vertices = []
        for token in coordinates:
            longitude, latitude, _ = token.split(",")
            vertices.append((round(float(longitude), 7), round(float(latitude), 7)))
        ident = fields["ROUTE_ID"]
        if ident in roads:
            raise ValueError(f"Duplicate ROUTE_ID {ident}")
        roads[ident] = (fields["STREET_ENAME"], fields["TRAVEL_DIRECTION"], vertices)
    return roads


def read_snapshots(archives, roads, output):
    observed = set()
    with (output / "snapshots.csv").open("w", encoding="utf-8", newline="") as meta, \
            (output / "observations.csv").open("w", encoding="utf-8", newline="") as data:
        snapshots = csv.writer(meta)
        observations = csv.writer(data)
        snapshots.writerow(("snapshot_id", "date", "time", "irn_version", "source_archive", "source_member"))
        observations.writerow(("snapshot_id", "segment_id", "speed", "valid"))
        snapshot_id = 0
        for path in archives:
            with ZipFile(path) as archive:
                for member in sorted(archive.namelist()):
                    doc = ET.fromstring(archive.read(member))
                    snapshot_id += 1
                    snapshots.writerow((snapshot_id, doc.findtext("date"), doc.findtext("time"),
                                        doc.findtext("irn_version"), path.name, member))
                    for segment in doc.find("segments"):
                        ident = segment.findtext("segment_id")
                        if ident in roads:
                            observed.add(ident)
                            observations.writerow((snapshot_id, ident, segment.findtext("speed"),
                                                   segment.findtext("valid")))
    return observed


def write_geometry(output, roads, observed):
    with (output / "register.csv").open("w", encoding="utf-8", newline="") as reg, \
            (output / "vertices.csv").open("w", encoding="utf-8", newline="") as geo:
        register = csv.writer(reg)
        vertices = csv.writer(geo)
        register.writerow(("ROUTE_ID", "STREET_ENAME", "TRAVEL_DIRECTION"))
        vertices.writerow(("ROUTE_ID", "vertex", "longitude", "latitude"))
        for ident in sorted(observed, key=int):
            name, direction, coordinates = roads[ident]
            register.writerow((ident, name, direction))
            vertices.writerows((ident, i, lon, lat) for i, (lon, lat) in enumerate(coordinates, 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("centerline", type=Path)
    parser.add_argument("archives", nargs="+", type=Path)
    args = parser.parse_args()
    roads = read_centerlines(args.centerline)
    observed = read_snapshots(args.archives, roads, args.output)
    write_geometry(args.output, roads, observed)


if __name__ == "__main__":
    main()
