"""Derive six zone points from the supplied TLC shapefile ZIP and lookup."""
import csv
import math
from pathlib import Path
import struct
import sys
from zipfile import ZipFile


NODES = {
    132: "JFK",
    138: "LaGuardia",
    161: "Midtown Center",
    162: "Midtown East",
    164: "Midtown South",
    230: "Times Square",
}


def inverse_state_plane():
    """Inverse NAD83 New York Long Island (EPSG:2263), in US survey feet."""
    axis = 6_378_137.0
    flattening = 1 / 298.257222101
    eccentricity = math.sqrt(flattening * (2 - flattening))
    first, second, origin = map(math.radians, (41.033333333333, 40.666666666667, 40.166666666667))

    def t(phi):
        value = eccentricity * math.sin(phi)
        return math.tan(math.pi / 4 - phi / 2) / ((1 - value) / (1 + value)) ** (eccentricity / 2)

    def m(phi):
        return math.cos(phi) / math.sqrt(1 - (eccentricity * math.sin(phi)) ** 2)

    n = math.log(m(first) / m(second)) / math.log(t(first) / t(second))
    factor = m(first) / (n * t(first) ** n)
    rho = axis * factor * t(origin) ** n

    def convert(x, y):
        x = (x - 984_250.0) * 1200 / 3937
        y = rho - y * 1200 / 3937
        tau = (math.hypot(x, y) / (axis * factor)) ** (1 / n)
        phi = math.pi / 2 - 2 * math.atan(tau)
        for _ in range(6):
            value = eccentricity * math.sin(phi)
            phi = math.pi / 2 - 2 * math.atan(tau * ((1 - value) / (1 + value)) ** (eccentricity / 2))
        return round(-74.0 + math.degrees(math.atan2(x, y) / n), 7), round(math.degrees(phi), 7)

    return convert


def read_shapes(path):
    with ZipFile(path) as archive:
        base = next(name[:-4] for name in archive.namelist()
                    if name.endswith(".shp") and not name.startswith("__MACOSX/"))
        shp, shx, dbf = (archive.read(base + suffix) for suffix in (".shp", ".shx", ".dbf"))
        projection = archive.read(base + ".prj").decode("ascii")
    if "NAD_1983_StatePlane_New_York_Long_Island_FIPS_3104_Feet" not in projection:
        raise ValueError(f"Unexpected projection: {projection}")
    rows, header, width = struct.unpack_from("<IHH", dbf, 4)
    fields = {}
    start = 1
    for descriptor in range(32, header - 1, 32):
        name = dbf[descriptor:descriptor + 11].rstrip(b"\0").decode("ascii")
        size = dbf[descriptor + 16]
        fields[name] = slice(start, start + size)
        start += size
    if rows != (len(shx) - 100) // 8 or start != width:
        raise ValueError("The zone index and attribute table disagree.")
    for i in range(rows):
        row = dbf[header + i * width:header + (i + 1) * width]
        zone = int(row[fields["LocationID"]])
        offset = 2 * struct.unpack_from(">i", shx, 100 + 8 * i)[0] + 8
        kind = struct.unpack_from("<i", shp, offset)[0]
        if kind != 5:
            raise ValueError(f"Expected a polygon for {zone}; got type {kind}.")
        size, count = struct.unpack_from("<ii", shp, offset + 36)
        indexes = struct.unpack_from(f"<{size}i", shp, offset + 44) + (count,)
        points = list(struct.iter_unpack("<dd", shp[offset + 44 + size * 4:offset + 44 + size * 4 + count * 16]))
        yield zone, [points[a:b] for a, b in zip(indexes, indexes[1:])]


def edges(ring):
    return zip(ring, ring[1:])


def area(ring):
    return sum(x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in edges(ring)) / 2


def crossings(ring, y):
    return [x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            for (x1, y1), (x2, y2) in edges(ring) if (y1 > y) != (y2 > y)]


def polygons(rings):
    shells = [[ring] for ring in rings if area(ring) < 0]
    for hole in (ring for ring in rings if area(ring) > 0):
        x, y = hole[0]
        owners = [shell for shell in shells if sum(v > x for v in crossings(shell[0], y)) % 2]
        if owners:
            min(owners, key=lambda s: abs(area(s[0]))).append(hole)
    return shells


def inside_point(polygon):
    """Midpoint of the longest interior interval on 11 horizontal scans."""
    low = min(y for _, y in polygon[0])
    high = max(y for _, y in polygon[0])
    best = (0.0, None)
    for i in range(1, 12):
        y = low + (high - low) * i / 12
        cuts = sorted(x for ring in polygon for x in crossings(ring, y))
        for left, right in zip(cuts[::2], cuts[1::2]):
            if right - left > best[0]:
                best = right - left, ((left + right) / 2, y)
    if best[1] is None:
        raise ValueError("Cannot locate an interior representative point.")
    return best[1]


def main(zones_path, lookup_path):
    with lookup_path.open(newline="", encoding="utf-8-sig") as stream:
        names = {int(row["LocationID"]): row["Zone"] for row in csv.DictReader(stream)}

    convert = inverse_state_plane()
    nodes = []
    for zone, rings in read_shapes(zones_path):
        if zone in NODES:
            largest = max(polygons(rings), key=lambda part: abs(area(part[0])))
            lon, lat = convert(*inside_point(largest))
            nodes.append((zone, names[zone], NODES[zone], lon, lat))

    if {node[0] for node in nodes} != set(NODES):
        raise ValueError("A selected location is missing a polygon.")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("node_id", "zone", "short_name", "longitude", "latitude"))
    writer.writerows(sorted(nodes))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
