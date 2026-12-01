"""Run independent replicates of the two directed-grid experiments in GLS-main Section 5."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, nullcontext
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from threading import Event, Lock
from uuid import uuid4

from replicate_tables import CASES, SIGNALS, export, summarize, tables


HERE = Path(__file__).resolve().parent
BENCH = HERE / "benchmarks"
PAIRED = HERE / "paired-panel"
BASE_SEED = {"signal": 20261011, "paired": 20261130}


def seed_for(study, rep, attempt=1):
    return BASE_SEED[study] + (rep - 1 + 50 * (attempt - 1)) * 100003


def available_cpus():
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return (getattr(os, "process_cpu_count", os.cpu_count)() or 1)


@contextmanager
def lock_root(root):
    # Kernel locks are released even if the coordinating process exits early.
    with (root / ".section5.lock").open("a+b") as lock:
        try:
            if os.name == "nt":
                import msvcrt
                if not lock.tell():
                    lock.write(b"0")
                    lock.flush()
                lock.seek(0)
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise RuntimeError(f"Another Section 5 command is using {root}") from exc
        yield


def write_json(file, value):
    pending = file.with_suffix(".tmp")
    pending.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    pending.replace(file)


def prepare_data(args, job, identity, env):
    """Classify only explicit generator rejections; software and fitting failures propagate."""
    file = job / "data.json"
    history = json.loads(file.read_text(encoding="utf-8")) if file.exists() else []
    study, rep = identity["study"], identity["replicate"]
    while True:
        if history:
            last = history[-1]
            if last["seed"] != seed_for(study, rep, len(history)):
                raise ValueError(f"Unexpected generation seed in {file}")
            if last["status"] == "accepted":
                return last["seed"]
            if last["status"] != "unstable":
                raise ValueError(f"Unexpected generation status in {file}")
            if args.unstable == "record":
                return None
        attempt = len(history) + 1
        seed = seed_for(study, rep, attempt)
        if seed > 2100000000:
            raise RuntimeError(f"Exhausted the reserved integer seeds for {job}")
        cmd = [args.rscript, "--vanilla"]
        if study == "signal":
            cmd += [HERE / "signal-strength/check_data.R", seed]
        else:
            cmd += [PAIRED / "run.R", "generate", job / "results", seed]
        log = job / f"data-{attempt:03d}.log"
        print(f"[{rep:03d} {study}] generate, seed {seed}", flush=True)
        with log.open("w", encoding="utf-8") as stream:
            rc = subprocess.run(list(map(str, cmd)), env=env, stdout=stream,
                                stderr=subprocess.STDOUT).returncode
        if rc not in (0, 42):
            raise RuntimeError(f"Generator error for {study} replicate {rep}. See {log}")
        status = "accepted" if rc == 0 else "unstable"
        history.append(dict(attempt=attempt, seed=seed, status=status))
        write_json(file, history)


def run_study(args, rep, study, gpu):
    seed = seed_for(study, rep)
    job = args.output / f"rep-{rep:03d}" / study
    folder = job / "results"
    identity = dict(study=study, replicate=rep, initial_seed=seed, device=args.device,
                    profile="full", unstable=args.unstable, signal_grid=list(SIGNALS))
    job.mkdir(parents=True, exist_ok=True)
    manifest = job / "run.json"
    if manifest.exists():
        if json.loads(manifest.read_text(encoding="utf-8")) != identity:
            raise ValueError(f"Existing run has different settings in {job}")
    elif folder.exists():
        raise ValueError(f"Results without a Section 5 run manifest in {job}")
    else:
        write_json(manifest, identity)

    env = dict(os.environ, GLS_GRID_WORKERS_PER_RUN=str(args.per_job),
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    seed = prepare_data(args, job, identity, env)
    if seed is None:
        return

    def stage(name, command, outputs, neural=False):
        done = job / f"{name}.done"
        if done.exists() and all((folder / out).is_file() for out in outputs):
            if name != "score":
                return
            try:
                list(tables(folder, study))
                return
            except (ValueError, OSError, KeyError):
                pass  # Rebuild the joined tables from the completed method outputs.
        done.unlink(missing_ok=True)
        if name == "fit" and study == "signal" and folder.exists():
            # The single-panel launcher requires a new folder. Preserve a failed fit for inspection.
            folder.rename(job / f"incomplete-fit-{uuid4().hex[:12]}")
        log = job / f"{name}.log"
        print(f"[{rep:03d} {study}] {name}", flush=True)
        with gpu if neural and args.device != "cpu" else nullcontext():
            with log.open("a", encoding="utf-8") as stream:
                result = subprocess.run(list(map(str, command)), env=env, stdout=stream,
                                        stderr=subprocess.STDOUT)
        if result.returncode or not all((folder / out).is_file() for out in outputs):
            raise RuntimeError(f"{study} replicate {rep}, stage {name} failed. See {log}")
        if name == "score":
            list(tables(folder, study))
        done.touch()

    r = [args.rscript, "--vanilla"]
    py = [sys.executable, "-u"]
    if study == "signal":
        dest = f"--result-dir={folder}"
        stage("fit", r + [HERE / "signal-strength/run.R", "--action=run", "--profile=full",
                          f"--cores={args.per_job}", f"--seed={seed}", f"--output={folder}"],
              ["GLS_simulation_summary.rds", "tables/predictive_performance.csv"])
        stage("sa", r + [BENCH / "run_sa_pgss.R", dest], ["tables/sa_pgss_benchmark_performance.csv"])
        stage("neural", py + [BENCH / "run_deep_benchmarks.py", "--result-dir", folder,
                              "--device", args.device], ["deep_benchmarks/deep_predictive_performance.csv"],
              neural=True)
        stage("score", r + [BENCH / "combine_benchmark_results.R", dest],
              ["tables/all_benchmark_performance.csv"])
    else:
        stage("fit", r + [PAIRED / "run.R", "full", folder, seed],
              ["evaluation/scores.csv", "evaluation/recovery.csv", "evaluation/trajectories.csv"])
        files = dict(prepare="pnar_test_predictions.csv", sa="sa_pgss_benchmark/sa_pgss_benchmark_results.rds",
                     neural="deep_benchmarks/deep_benchmark_manifest.json")
        for name in ("prepare", "sa", "neural", "score"):
            outputs = ([f"benchmarks/{case}/{files[name]}" for case in CASES] if name in files
                       else ["evaluation/benchmark_comparison.csv"])
            stage(name, py + [PAIRED / "run_benchmarks.py", folder, "--rscript", args.rscript,
                              "--device", args.device, "--filter-jobs", 1, "--stage", name],
                  outputs, neural=(name == "neural"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("plan", "run", "summary"))
    parser.add_argument("--study", choices=("both", *BASE_SEED), default="both")
    parser.add_argument("--first", type=int, default=1)
    parser.add_argument("--last", type=int, default=50)
    parser.add_argument("--workers", type=int, default=2, help="Maximum simultaneous replicates")
    parser.add_argument("--cores", type=int, default=available_cpus(), help="Total CPU budget")
    parser.add_argument("--device", choices=("cpu", "cuda", "mps"), default="cpu")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--unstable", choices=("redraw", "record"), default="redraw",
                        help="Treatment of an explicitly rejected data-generating draw")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not 1 <= args.first <= args.last <= 50 or min(args.workers, args.cores) < 1:
        parser.error("Use replicate IDs from 1 through 50 and positive CPU/worker limits.")
    if args.action != "plan" and args.output is None:
        parser.error("Supply --output pointing to an external result directory.")
    if args.output is not None:
        args.output = args.output.expanduser().resolve()
        if args.output.is_relative_to(HERE.parents[2]):
            parser.error("Keep batch results outside the repository.")
    reps = range(args.first, args.last + 1)
    studies = list(BASE_SEED) if args.study == "both" else [args.study]
    budget = min(args.cores, available_cpus())
    args.per_job = min(3, budget)
    workers = min(args.workers, len(reps), max(1, budget // args.per_job))
    if args.action != "summary":
        print(f"Replicates {args.first}..{args.last}; up to {workers} at once, "
              f"{args.per_job} CPU workers per replicate; neural device {args.device}.", flush=True)
        for study in studies:
            print(f"{study}: signals {', '.join(SIGNALS)}; {len(reps)} replicates; seeds {seed_for(study, reps[0])}.."
                  f"{seed_for(study, reps[-1])}, stride 100003; formal 3 x 5000 (4000 warmup).", flush=True)
    if args.action == "plan":
        return
    if args.action == "summary" and not args.output.is_dir():
        parser.error(f"Missing batch output: {args.output}")
    args.output.mkdir(parents=True, exist_ok=True)
    with lock_root(args.output):
        if args.action == "run":
            args.rscript = shutil.which(args.rscript)
            if not args.rscript:
                parser.error("Rscript is unavailable. Pass its path with --rscript.")
            packages = ["bdynets"] + (["glmnet", "filelock", "jsonlite"] if "paired" in studies else [])
            expr = "stopifnot(" + ", ".join(f'requireNamespace("{p}", quietly=TRUE)' for p in packages) + ")"
            subprocess.run([args.rscript, "--vanilla", "-e", expr], check=True)
            check = "import numpy, pandas, torch"
            if args.device != "cpu":
                check += f"; assert torch.{('cuda' if args.device == 'cuda' else 'backends.mps')}.is_available()"
            subprocess.run([sys.executable, "-c", check], check=True)
            gpu, failed = Lock(), Event()

            def one(rep):
                for study in studies:
                    if failed.is_set():
                        return
                    try:
                        run_study(args, rep, study, gpu)
                    except Exception:
                        failed.set()
                        raise

            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(one, reps))
        target = args.output / "summaries" / f"rep-{args.first:03d}-{args.last:03d}"
        for study in studies:
            panels = []
            devices = set()
            policies = set()
            attempts = []
            for rep in reps:
                job = args.output / f"rep-{rep:03d}" / study
                if not (job / "run.json").is_file() or not (job / "data.json").is_file():
                    raise ValueError(f"Incomplete results: {job}")
                saved = json.loads((job / "run.json").read_text(encoding="utf-8"))
                if saved.get("signal_grid") != list(SIGNALS):
                    raise ValueError(f"Signal settings differ in {job}; use a separate output for this design")
                if (saved["study"], saved["replicate"], saved["initial_seed"]) != (study, rep, seed_for(study, rep)):
                    raise ValueError(f"Inconsistent replicate metadata: {job}")
                history = json.loads((job / "data.json").read_text(encoding="utf-8"))
                if not history:
                    raise ValueError(f"Missing generation history: {job}")
                for i, row in enumerate(history, 1):
                    if (row["attempt"], row["seed"]) != (i, seed_for(study, rep, i)) or (
                            i < len(history) and row["status"] != "unstable"):
                        raise ValueError(f"Inconsistent generation history: {job}")
                    attempts.append(dict(replicate=rep, **row))
                policies.add(saved["unstable"])
                devices.add(saved["device"])
                if history[-1]["status"] == "unstable" and saved["unstable"] == "record":
                    continue
                if history[-1]["status"] != "accepted" or not (job / "score.done").is_file():
                    raise ValueError(f"Incomplete results: {job}")
                panels.append((rep, history[-1]["seed"], job / "results"))
            if len(devices) != 1 or len(policies) != 1:
                raise ValueError(f"Device or generator policy differs across {study} replicates")
            target.mkdir(parents=True, exist_ok=True)
            export(target / f"{study}_generation.csv", ("replicate", "attempt", "seed", "status"), attempts)
            if panels:
                summarize(study, panels, target)
            print(f"{study}: {len(panels)} scored / {len(reps)} requested; {len(attempts)} generation attempts.")
        print(f"Summary tables: {target}")


if __name__ == "__main__":
    main()
