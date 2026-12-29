# Set up local mapping examples

The [paper inputs](../README.md#prepared-study-inputs) work without these downloads. Use this guide for the separate mapping tutorials. Review [source terms](../RIGHTS.md) first. Run from the repository root with Python 3.9+ and curl. The [setup script](../setup.py) checks source hashes and refuses to replace existing files.

## Divvy

```sh
python3 data/setup.py divvy
Rscript examples/DivvyBike/run.R --offline
```

The script downloads the January 2026 archive from [Divvy](https://divvybikes.com/system-data), verifies the monthly CSV and selects departures on January 1. It preserves the original order and checks the [1,950-trip sample](divvy/source-manifest.csv). To use an existing monthly ZIP or CSV, add `--sources /path/to/monthly-files` to the Python command.

## Metropolis

```sh
python3 data/setup.py metropolis
Rscript examples/metropolis/run.R --offline
```

Install NumPy, pandas and PyArrow in the Python environment used by R. The script requests the two City Traffic M Parquets from [Kaggle version 4](https://www.kaggle.com/datasets/mightyneghbor/city-traffic-benchmarks/versions/4) and checks their original digests. It retains October 18, 2024. If the provider requests sign-in, obtain the two [named files](metropolis/source-manifest.csv) from Kaggle and use `python3 data/setup.py metropolis --sources /path/to/parquets`. A rebuilt Parquet may have different encoding. Its local checksum is saved separately.

## PeMS and other project bundles

The [Caltrans portal](https://pems.dot.ca.gov/) supplies traffic records. The June 16, 2026 flow and speed examples also use dated station selections, CHP records, annotations and a case register. The public feed alone cannot reconstruct the [exact inputs](pems/source-manifest.csv). Use an authorized project copy for these two tutorials. For an immediately runnable alternative, use the [paper study](../../GLS-paper/applications/pems/workstation/).

```sh
python3 data/setup.py pems --from-dir /path/to/authorized-copy
python3 data/setup.py pems --check
Rscript examples/pems-flow/run.R --offline
Rscript examples/pems-speed/run.R --offline
```

For an authorized HTTPS mirror, replace `--from-dir /path/to/authorized-copy` with `--base-url https://your-host.example/project/`. Both options use the repository-relative paths in [local-files.csv](../local-files.csv). The same options restore archived material by group. Use `python3 data/setup.py --help` to list groups. Use trusted sources only.

The working files are ignored by Git. Keep a separate copy before switching branches. [Removal requests](../../README.md#demo-data-and-removal-requests)
