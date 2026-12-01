"""Run the five external Simulation 1 competitors on each frozen paired-grid input."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SIGNALS = dict(mixed_dynamic=.1, physical_dynamic=.1, physical_static=.1,
               mixed_static=.1, strong_mixed_dynamic=.15, null=0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--shared", type=Path, default=HERE.parent / "benchmarks")
    parser.add_argument("--rscript", default=shutil.which("Rscript"))
    parser.add_argument("--device", choices=["cpu", "cuda", "mps"], default="cpu")
    parser.add_argument("--filter-jobs", type=int, default=2)
    parser.add_argument("--stage", choices=["all", "prepare", "sa", "neural", "score"], default="all")
    args = parser.parse_args()
    if not args.rscript or args.filter_jobs < 1:
        parser.error("Supply Rscript and a positive number of filter jobs.")
    root = args.run.resolve()
    with (root / "generator_summary.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != len(SIGNALS) or {r["case"]: float(r["signal"]) for r in rows} != SIGNALS:
        raise ValueError("Expected a paired panel with high signal 0.15. Generate it in a fresh directory.")
    shared = args.shared.resolve()
    logs = root / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

    def execute(case, stage, command):
        with (logs / f"benchmark_{case}_{stage}.log").open("a", encoding="utf-8") as log:
            subprocess.run(list(map(str, command)), stdout=log, stderr=subprocess.STDOUT,
                           env=env, check=True)

    def one_case(case, stage):
        folder = root / "benchmarks" / case
        sig = f"{SIGNALS[case]:.2f}"
        src = root / "inputs" / f"{case}.rds"
        if stage == "prepare":
            execute(case, stage, [args.rscript, "--vanilla", HERE / "prepare_benchmarks.R", src, folder])
            return
        stamp = folder / "input_md5.txt"
        if not stamp.is_file() or hashlib.md5(src.read_bytes()).hexdigest() != stamp.read_text().strip():
            raise ValueError(f"Prepare the frozen input {case} before running benchmarks.")
        if stage == "sa":
            if not (folder / "sa_pgss_benchmark" / "sa_pgss_benchmark_results.rds").is_file():
                execute(case, stage, [args.rscript, "--vanilla", shared / "run_sa_pgss.R",
                                       f"--result-dir={folder}", f"--signals={sig}"])
        elif stage == "neural":
            output = folder / "deep_benchmarks" / "deep_benchmark_manifest.json"
            if not output.is_file():
                execute(case, stage, [sys.executable, "-u", shared / "run_deep_benchmarks.py",
                                       "--result-dir", folder, "--signals", sig,
                                       "--device", args.device])

    def run_filters():
        with ThreadPoolExecutor(max_workers=args.filter_jobs) as pool:
            list(pool.map(lambda case: one_case(case, "sa"), SIGNALS))

    def run_neural():
        for case in SIGNALS:
            one_case(case, "neural")

    if args.stage in ("prepare", "all"):
        for case in SIGNALS:
            one_case(case, "prepare")
    if args.stage == "all":
        with ThreadPoolExecutor(max_workers=2) as pool:
            filters = pool.submit(run_filters)
            run_neural()
            filters.result()
    elif args.stage == "sa":
        run_filters()
    elif args.stage == "neural":
        run_neural()
    if args.stage in ("all", "score"):
        execute("all", "score", [args.rscript, "--vanilla", HERE / "score_benchmarks.R", root])


if __name__ == "__main__":
    main()
