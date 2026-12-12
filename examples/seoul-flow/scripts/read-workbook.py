"""Read the September 16 counts and coordinates from the supplied TOPIS workbook."""

import argparse
import csv
import gzip
import math
import re
from pathlib import Path

from openpyxl import load_workbook


HEADERS = [f"{hour:02d}:00" for hour in range(24)]
DIRECTIONS = {"유입", "유출"}


def numeric(value):
    return type(value) in (int, float) and math.isfinite(value) and value >= 0


def write_station_day(workbook_file, station_file):
    workbook = load_workbook(workbook_file, read_only=True, data_only=True)
    observations = workbook["2026년 09월"].iter_rows(max_col=31, values_only=True)
    header = next(observations)
    assert tuple(header[7:31]) == tuple(f"{hour}시" for hour in range(24))
    day = list(observations)
    assert all(row[0] == 20260916 for row in day)
    coords = {}
    sites = workbook["수집지점 주소 및 좌표"].iter_rows(max_col=12, values_only=True)
    next(sites)
    site = None
    for row in sites:
        if row[0] and re.fullmatch(r"[A-Z]-\d{2}", str(row[0])):
            site = row[0]
        elif row[0]:
            continue
        if site and row[1] in DIRECTIONS:
            coords[site, row[1]] = row[2:9]
    assert len(coords) == 278
    workbook.close()

    with gzip.open(station_file, "wt", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(["site", "direction", "site_name", "lat", "lon", "address",
                         "street_address", "direction_descriptor", *HEADERS])
        for row in day:
            counts = row[7:31]
            if not all(map(numeric, counts)):
                continue
            key = row[4], row[5]
            place, _, lat, lon, address, street, label = coords[key]
            assert numeric(lat) and numeric(lon)
            writer.writerow([*key, place, lat, lon, address, street, label, *counts])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("station_csv", type=Path)
    args = parser.parse_args()
    write_station_day(args.workbook, args.station_csv)
