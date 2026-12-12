"""Read the three analysis fields from the TLC day Parquet."""
import csv
from pathlib import Path
import sys

import pyarrow.parquet as pq


COLUMNS = ["tpep_pickup_datetime", "PULocationID", "DOLocationID"]


def main(path):
    trips = pq.read_table(path, columns=COLUMNS)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows(zip(*(column.to_pylist() for column in trips.columns)))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
