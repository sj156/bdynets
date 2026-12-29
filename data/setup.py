"""Install local demo inputs. Run python3 data/setup.py --help."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import tempfile
from urllib.parse import quote
import zipfile

ROOT = Path(__file__).resolve().parents[1]
GROUPS = {}
with (ROOT / "data/local-files.csv").open() as stream:
    for row in csv.DictReader(stream):
        GROUPS.setdefault(row["group"], {})[row["path"]] = row["sha256"]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def check(path, expected):
    if not path.is_file() or sha(path) != expected:
        raise SystemExit(f"Missing or different file: {path}. Check the source/version. Existing files are never replaced.")


def download(url, dest):
    if not url.startswith("https://"):
        raise SystemExit("Supply an HTTPS URL.")
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["curl", "--proto", "=https", "-fsSL", "--retry", "2",
                    "--connect-timeout", "30", "-o", str(dest), url], check=True)


def month(code, temp, sources):
    name = code + "-divvy-tripdata.csv"
    target = temp / name
    if sources and (sources / name).is_file():
        shutil.copyfile(sources / name, target)
        return target
    archive = (sources or temp) / (name[:-3] + "zip")
    if not sources:
        download("https://divvy-tripdata.s3.amazonaws.com/" + archive.name, archive)
    with zipfile.ZipFile(archive) as z:
        # The provider's January 2026 ZIP labels the CSV 202501.
        members = [p for p in z.namelist() if p.endswith(".csv") and not p.startswith("__MACOSX/")]
        if len(members) != 1:
            raise SystemExit(f"Unexpected members in {archive}")
        with z.open(members[0]) as src, target.open("wb") as out:
            shutil.copyfileobj(src, out)
    return target


def prepare(group, stage, sources):
    targets = [stage / p for p in GROUPS[group]]
    for f in targets:
        f.parent.mkdir(parents=True, exist_ok=True)
    if group == "divvy":
        data = month("202601", stage, sources)
        check(data, "45727d18d0bd45f794651c8abccaf039483e540da8fcf8b1fcc7df9378e3b7e0")
        with data.open("rb") as src, targets[0].open("wb") as out:
            out.write(next(src))
            for line in src:
                if line.split(b",", 3)[2].strip(b'"').startswith(b"2026-01-01 "):
                    out.write(line)
    elif group == "metropolis":
        import pyarrow.parquet as pq
        import pyarrow as pa
        with (ROOT / "data/raw/metropolis/source-manifest.csv").open() as stream:
            for item in csv.DictReader(stream):
                name = item["file"]
                full = stage / name
                if sources:
                    full = sources / name
                else:
                    download("https://www.kaggle.com/api/v1/datasets/download/"
                             "mightyneghbor/city-traffic-benchmarks/" + name +
                             "?datasetVersionNumber=4", full)
                    if zipfile.is_zipfile(full):
                        with zipfile.ZipFile(full) as z, z.open(name) as src, (stage / "unpacked").open("wb") as dest:
                            shutil.copyfileobj(src, dest)
                        full = stage / "unpacked"
                check(full, item["source_sha256"])
                target = stage / "data/raw/metropolis" / name
                if "static" in name:
                    shutil.copyfile(full, target)
                else:
                    # Read the 288 selected rows in column batches to bound memory.
                    parquet = pq.ParquetFile(full)
                    times = parquet.read(columns=["timestamp"]).column(0).to_numpy()
                    ids = [i for i, t in enumerate(times) if str(t)[:10] == "2024-10-18"]
                    if len(ids) != 288:
                        raise SystemExit("Unexpected timestamp coverage in version 4")
                    names = parquet.schema_arrow.names
                    cols = []
                    for start in range(0, len(names), 256):
                        cols.extend(parquet.read(columns=names[start:start+256]).take(ids).columns)
                    pq.write_table(pa.Table.from_arrays(cols, names=names), target)
    else:
        raise SystemExit("No verified public URL for this bundle. Use --from-dir or --base-url with an authorized copy. See data/README.md.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=sorted(GROUPS))
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--from-dir", type=Path, help="Authorized local mirror with repository-relative paths")
    opts.add_argument("--base-url", help="Authorized HTTPS mirror with repository-relative paths")
    opts.add_argument("--sources", type=Path, help="Directory of original upstream downloads")
    opts.add_argument("--check", action="store_true", help="Verify existing files without network access")
    args = parser.parse_args()
    items = GROUPS[args.group]
    rebuilt = args.group == "metropolis" and not (args.from_dir or args.base_url)
    receipt = ROOT / "data/raw/metropolis/volume.local.sha256"
    if args.sources and args.group not in ("divvy", "metropolis"):
        parser.error("Use --from-dir for a prepared project bundle.")
    missing = []
    for name, digest in items.items():
        target = ROOT / name
        if not target.exists():
            missing.append(name)
        elif name.endswith("-volume.parquet") and receipt.exists() and sha(target) != digest:
            check(target, receipt.read_text().strip())
        else:
            check(target, digest)
    if args.check and missing:
        raise SystemExit("Missing: " + ", ".join(missing))
    if not missing:
        print("Already present:", args.group)
        return
    with tempfile.TemporaryDirectory() as folder:
        stage = Path(folder)
        if args.from_dir or args.base_url:
            for name in missing:
                target = stage / name
                target.parent.mkdir(parents=True, exist_ok=True)
                if args.from_dir:
                    shutil.copyfile(args.from_dir / name, target)
                else:
                    download(args.base_url.rstrip("/") + "/" + quote(name), target)
        else:
            prepare(args.group, stage, args.sources)
        for name in missing:
            if rebuilt and name.endswith("-volume.parquet"):
                # Encoding varies across PyArrow versions. The parent was verified.
                volume_hash = sha(stage / name)
            else:
                check(stage / name, items[name])
        for name in missing:
            target = ROOT / name
            target.parent.mkdir(parents=True, exist_ok=True)
            with (stage / name).open("rb") as src, target.open("xb") as out:
                shutil.copyfileobj(src, out)
            if rebuilt and name.endswith("-volume.parquet"):
                receipt.write_text(volume_hash + "\n")
    print("Installed:", args.group)


if __name__ == "__main__":
    try:
        main()
    except (OSError, subprocess.CalledProcessError, zipfile.BadZipFile) as exc:
        raise SystemExit(f"Setup failed: {exc}. See data/raw/README.md for local import options.")
