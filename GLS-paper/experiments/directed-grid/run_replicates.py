"""Run the two manuscript Section 5 designs with independent GLS and benchmark arms."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, ExitStack
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from threading import Event, Lock

from replicate_tables import CASES, SIGNALS, PAIRED_SIGNALS, summarize, tables, export

HERE = Path(__file__).resolve().parent
BENCH = HERE / "benchmarks"
PAIRED = HERE / "paired-panel"
BASE_SEED = {"signal": 20261011, "paired": 20261130}


def seed_for(study, rep, attempt=1):
    return BASE_SEED[study] + (rep - 1 + 50 * (attempt - 1)) * 100003


def available_cpus():
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return getattr(os, "process_cpu_count", os.cpu_count)() or 1


@contextmanager
def file_lock(path, wait=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+b") as stream:
        if os.name == "nt":
            import msvcrt
            if not stream.tell():
                stream.write(b"0")
                stream.flush()
            stream.seek(0)
            mode = msvcrt.LK_NBLCK
            while True:
                try:
                    msvcrt.locking(stream.fileno(), mode, 1)
                    break
                except OSError:
                    if not wait:
                        raise RuntimeError(f"Another command is using {path}")
                    import time
                    time.sleep(.2)
        else:
            import fcntl
            mode = fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB)
            try:
                fcntl.flock(stream, mode)
            except OSError as exc:
                raise RuntimeError(f"Another command is using {path}") from exc
        try:
            yield
        finally:
            if os.name == "nt":
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream, fcntl.LOCK_UN)


def write_json(file, value):
    pending = file.with_suffix(f".{os.getpid()}.tmp")
    pending.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    pending.replace(file)


def hashes(folder, files):
    return {Path(file).as_posix(): hashlib.sha256((folder / file).read_bytes()).hexdigest()
            for file in files}


def scientific_sources():
    sources = sorted(p for p in HERE.rglob("*") if p.suffix in (".R", ".py") and
                     not any(part in ("reference", "output", "__pycache__") for part in p.relative_to(HERE).parts))
    return hashlib.sha256(json.dumps(hashes(HERE, [p.relative_to(HERE) for p in sources]),
                                     sort_keys=True).encode()).hexdigest()


def prepare_data(args, job, identity, env):
    history_file = job / "data.json"
    history = json.loads(history_file.read_text(encoding="utf-8")) if history_file.exists() else []
    study, rep = identity["study"], identity["replicate"]
    folder = job / "results"
    while True:
        if history:
            last = history[-1]
            if last["seed"] != seed_for(study, rep, len(history)):
                raise ValueError(f"Unexpected generation seed in {history_file}")
            if last["status"] == "accepted":
                files = last.get("input_hashes")
                if not files or hashes(folder, files) != files:
                    raise ValueError(f"Frozen inputs changed in {folder}")
                return last["seed"]
            if last["status"] != "unstable":
                raise ValueError(f"Unexpected generation status in {history_file}")
            if args.unstable == "record":
                return None
        attempt = len(history) + 1
        seed = seed_for(study, rep, attempt)
        if seed > 2100000000:
            raise RuntimeError(f"Exhausted the reserved integer seeds for {job}")
        command = [args.rscript, "--vanilla"]
        if study == "signal":
            command += [HERE / "signal-strength/run_arms.R", "data", folder, seed]
        else:
            command += [PAIRED / "run.R", "generate", folder, seed]
        log = job / f"data-{attempt:03d}.log"
        print(f"[{rep:03d} {study}] generate, seed {seed}", flush=True)
        with log.open("a", encoding="utf-8") as stream:
            rc = subprocess.run(list(map(str, command)), env=env, stdout=stream,
                                stderr=subprocess.STDOUT).returncode
        if rc not in (0, 42):
            raise RuntimeError(f"Generator error for {study} replicate {rep}. See {log}")
        row = dict(attempt=attempt, seed=seed, status="accepted" if rc == 0 else "unstable")
        if rc == 0:
            files = ([Path("inputs/panels.rds"), Path("input_manifest.csv")] +
                     sorted(p.relative_to(folder) for p in (folder / "benchmark_data").iterdir())
                     if study == "signal" else
                     sorted(p.relative_to(folder) for p in (folder / "inputs").iterdir()) +
                     [Path("generator_summary.csv"), Path("pilot_calibration.csv")])
            row["input_hashes"] = hashes(folder, files)
        history.append(row)
        write_json(history_file, history)


def execute_stage(args, job, study, name, command, outputs, env, gpu, neural=False):
    folder = job / "results"
    done = job / f"{name}.done"
    if done.exists():
        saved = json.loads(done.read_text(encoding="utf-8"))
        try:
            if saved.get("outputs") == hashes(folder, outputs):
                return
        except FileNotFoundError:
            pass
    done.unlink(missing_ok=True)
    log = job / f"{name}.log"
    print(f"[{job.parent.name} {study}] {name}", flush=True)
    with ExitStack() as stack:
        if neural and args.device != "cpu":
            stack.enter_context(gpu)
            stack.enter_context(file_lock(args.output / ".neural-device.lock", wait=True))
        with log.open("a", encoding="utf-8") as stream:
            result = subprocess.run(list(map(str, command)), env=env, stdout=stream,
                                    stderr=subprocess.STDOUT)
    if result.returncode or not all((folder / out).is_file() for out in outputs):
        raise RuntimeError(f"{job.name}, stage {name} failed. See {log}")
    write_json(done, {"outputs": hashes(folder, outputs)})


def collect_if_ready(args, job, study, seed, env, gpu):
    if not all((job / f"{arm}.done").exists() for arm in ("gls", "benchmarks")):
        return False
    with file_lock(job / ".collect.lock", wait=True):
        folder = job / "results"
        r = [args.rscript, "--vanilla"]
        py = [sys.executable, "-u"]
        stage = lambda name, command, outputs: execute_stage(
            args, job, study, name, command, outputs, env, gpu)
        if study == "signal":
            stage("join", r + [HERE / "signal-strength/run_arms.R", "collect", folder, seed],
                  ["tables/predictive_performance.csv"])
            stage("score", r + [BENCH / "combine_benchmark_results.R", f"--result-dir={folder}"],
                  ["tables/all_benchmark_performance.csv"])
        else:
            stage("join", r + [PAIRED / "run.R", "collect", folder, seed],
                  ["evaluation/scores.csv", "evaluation/recovery.csv", "evaluation/trajectories.csv"])
            stage("score", py + [PAIRED / "run_benchmarks.py", folder, "--rscript", args.rscript,
                                "--device", args.device, "--stage", "score"],
                  ["evaluation/benchmark_comparison.csv"])
        list(tables(folder, study))
    return True


def run_study(args, rep, study, gpu):
    job = args.output / f"rep-{rep:03d}" / study
    folder = job / "results"
    job.mkdir(parents=True, exist_ok=True)
    identity = dict(format=2, study=study, replicate=rep, initial_seed=seed_for(study, rep),
                    profile="full", unstable=args.unstable, signal_grid=list(SIGNALS),
                    physical_affinity="graph_laplace", paired_signals=PAIRED_SIGNALS,
                    sources=args.sources, r_runtime=args.r_runtime)
    env = dict(os.environ, GLS_GRID_WORKERS_PER_RUN=str(args.per_job),
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    with file_lock(job / ".data.lock", wait=True):
        manifest = job / "run.json"
        if manifest.exists():
            if json.loads(manifest.read_text(encoding="utf-8")) != identity:
                raise ValueError(f"Existing run has different settings in {job}. Use a fresh output for this design.")
        elif folder.exists():
            raise ValueError(f"Results without a Section 5 run manifest in {job}")
        else:
            write_json(manifest, identity)
        seed = prepare_data(args, job, identity, env)
    if seed is None or args.action == "data":
        return
    arms = ("gls", "benchmarks") if args.arm == "all" else (args.arm,)
    r = [args.rscript, "--vanilla"]
    py = [sys.executable, "-u"]
    stage = lambda name, command, outputs, neural=False: execute_stage(
        args, job, study, name, command, outputs, env, gpu, neural)
    for arm in arms:
        with file_lock(job / f".{arm}.lock"):
            settings = dict(arm=arm, sources=args.sources, r_runtime=args.r_runtime)
            if arm == "benchmarks":
                settings.update(device=args.device, python=args.python_runtime)
            settings_file = job / f"{arm}-settings.json"
            if settings_file.exists() and json.loads(settings_file.read_text(encoding="utf-8")) != settings:
                raise ValueError(f"Arm settings changed in {job}")
            write_json(settings_file, settings)
            if study == "signal":
                if arm == "gls":
                    stage("fit", r + [HERE / "signal-strength/run_arms.R", "gls", folder, seed],
                          ["GLS_simulation_summary.rds", "tables/gls_performance.csv"])
                else:
                    stage("pnar", r + [HERE / "signal-strength/run_arms.R", "pnar", folder, seed],
                          ["tables/pnar_performance.csv"])
                    stage("sa", r + [BENCH / "run_sa_pgss.R", f"--result-dir={folder}"],
                          ["tables/sa_pgss_benchmark_performance.csv"])
                    stage("neural", py + [BENCH / "run_deep_benchmarks.py", "--result-dir", folder,
                                         "--device", args.device],
                          ["deep_benchmarks/deep_predictive_performance.csv"], neural=True)
            elif arm == "gls":
                outputs = [f"fits/{case}/{method}/score.rds" for case in CASES
                           for method in ("static_physical", "dynamic_constant", "dynamic_physical")]
                stage("fit", r + [PAIRED / "run.R", "gls", folder, seed], outputs)
            else:
                stage("lasso", r + [PAIRED / "run.R", "lasso", folder, seed],
                      [f"fits/{case}/lasso/score.rds" for case in CASES])
                outputs = dict(prepare="pnar_test_predictions.csv",
                               sa="sa_pgss_benchmark/sa_pgss_benchmark_results.rds",
                               neural="deep_benchmarks/deep_benchmark_manifest.json")
                for name, file in outputs.items():
                    stage(name, py + [PAIRED / "run_benchmarks.py", folder, "--rscript", args.rscript,
                                      "--device", args.device, "--filter-jobs", 1, "--stage", name],
                          [f"benchmarks/{case}/{file}" for case in CASES], neural=name == "neural")
            write_json(job / f"{arm}.done", settings)
    collect_if_ready(args, job, study, seed, env, gpu)


def collect_batch(args, reps, studies, require_complete):
    target = args.output / "summaries" / f"rep-{args.first:03d}-{args.last:03d}"
    for study in studies:
        panels, attempts, policies, runtimes = [], [], set(), set()
        for rep in reps:
            job = args.output / f"rep-{rep:03d}" / study
            manifest, history_file = job / "run.json", job / "data.json"
            if not manifest.is_file() or not history_file.is_file():
                if require_complete:
                    raise ValueError(f"Incomplete results: {job}")
                return
            saved = json.loads(manifest.read_text(encoding="utf-8"))
            if (saved.get("format"), saved["study"], saved["replicate"], saved["initial_seed"],
                    saved.get("signal_grid"), saved.get("paired_signals")) != (
                    2, study, rep, seed_for(study, rep), list(SIGNALS), PAIRED_SIGNALS):
                raise ValueError(f"Inconsistent replicate metadata: {job}")
            history = json.loads(history_file.read_text(encoding="utf-8"))
            if not history:
                raise ValueError(f"Missing generation history: {job}")
            for i, row in enumerate(history, 1):
                if (row["attempt"], row["seed"]) != (i, seed_for(study, rep, i)) or (
                        i < len(history) and row["status"] != "unstable"):
                    raise ValueError(f"Inconsistent generation history: {job}")
                attempts.append(dict(replicate=rep, **{key: row[key] for key in ("attempt", "seed", "status")}))
            policies.add(saved["unstable"])
            if history[-1]["status"] == "unstable" and saved["unstable"] == "record":
                continue
            if history[-1]["status"] != "accepted" or not (job / "score.done").is_file():
                if require_complete:
                    raise ValueError(f"Incomplete results: {job}")
                return
            if hashes(job / "results", history[-1]["input_hashes"]) != history[-1]["input_hashes"]:
                raise ValueError(f"Frozen inputs changed in {job}")
            for arm in ("gls", "benchmarks"):
                settings = json.loads((job / f"{arm}-settings.json").read_text(encoding="utf-8"))
                runtimes.add(json.dumps((arm, settings), sort_keys=True))
            scored = json.loads((job / "score.done").read_text(encoding="utf-8"))
            if hashes(job / "results", scored["outputs"]) != scored["outputs"]:
                raise ValueError(f"Scored outputs changed in {job}")
            list(tables(job / "results", study))
            panels.append((rep, history[-1]["seed"], job / "results"))
        if len(policies) != 1 or len(runtimes) > 2:
            raise ValueError(f"Software, device or generator policy differs across {study} replicates")
        target.mkdir(parents=True, exist_ok=True)
        export(target / f"{study}_generation.csv", ("replicate", "attempt", "seed", "status"), attempts)
        if panels:
            summarize(study, panels, target)
        print(f"{study}: {len(panels)} scored / {len(reps)} requested; {len(attempts)} generation attempts.")
    print(f"Summary tables: {target}")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("plan", "data", "run", "summary"))
    parser.add_argument("--arm", choices=("all", "gls", "benchmarks"), default="all")
    parser.add_argument("--study", choices=("both", *BASE_SEED), default="both")
    parser.add_argument("--first", type=int, default=1)
    parser.add_argument("--last", type=int, default=10)
    parser.add_argument("--workers", type=int, default=2, help="Maximum simultaneous independent replicates")
    parser.add_argument("--cores", type=int, default=available_cpus(), help="CPU budget for this invocation")
    parser.add_argument("--device", choices=("cpu", "cuda", "mps"), default="cpu")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--unstable", choices=("redraw", "record"), default="redraw")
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
    args.per_job = min(3, budget) if args.arm != "benchmarks" and args.action != "data" else 1
    workers = min(args.workers, len(reps), max(1, budget // args.per_job))
    if args.action != "summary":
        print(f"Arm {args.arm}; replicates {args.first}..{args.last}; up to {workers} at once, "
              f"at most {args.per_job} CPU workers per replicate; neural device {args.device}.", flush=True)
        for study in studies:
            print(f"{study}: {len(reps)} replicates; seeds {seed_for(study,reps[0])}..{seed_for(study,reps[-1])}; "
                  "GLS 3 x 5000 iterations including 4000 warmup; Graph-Laplace physical affinity.", flush=True)
        if "signal" in studies:
            print("Section 5.1 signals: " + ", ".join(SIGNALS))
        if "paired" in studies:
            print("Section 5.2 conditions: " + ", ".join(f"{case}={q:.2f}" for case,q in PAIRED_SIGNALS.items()))
        print("Benchmarks: PNAR(1), PNAR(2), sa-PGSS, STGCN, Graph WaveNet; paired also has Poisson lasso.")
    if args.action == "plan":
        return
    if args.action == "summary":
        if not args.output.is_dir():
            parser.error(f"Missing batch output: {args.output}")
        with file_lock(args.output / ".summary.lock", wait=True):
            collect_batch(args, reps, studies, require_complete=True)
        return
    args.output.mkdir(parents=True, exist_ok=True)
    args.rscript = shutil.which(args.rscript)
    if not args.rscript:
        parser.error("Rscript is unavailable. Pass its path with --rscript.")
    packages = ["bdynets", "digest", "filelock"]
    if args.action == "run" and args.arm != "gls" and "paired" in studies:
        packages.append("glmnet")
    expression = 'stopifnot(' + ','.join(f'requireNamespace("{p}",quietly=TRUE)' for p in packages) + ')'
    subprocess.run([args.rscript, "--vanilla", "-e", expression], check=True)
    query = ('p<-find.package("bdynets"); f<-list.files(file.path(p,c("R","libs")),recursive=TRUE,full.names=TRUE);'
             'cat(as.character(getRversion()),as.character(packageVersion("bdynets")),'
             'digest::digest(unname(tools::md5sum(sort(f))),algo="sha256"))')
    args.r_runtime = subprocess.check_output([args.rscript, "--vanilla", "-e", query], text=True).strip()
    args.sources = scientific_sources()
    args.python_runtime = None
    if args.action == "run" and args.arm != "gls":
        query = ("import json,platform,numpy,pandas,torch;"
                 "print(json.dumps(dict(python=platform.python_version(),numpy=numpy.__version__,"
                 "pandas=pandas.__version__,torch=str(torch.__version__)),sort_keys=True))")
        args.python_runtime = json.loads(subprocess.check_output([sys.executable, "-c", query], text=True))
        if args.device != "cpu":
            device = "cuda" if args.device == "cuda" else "backends.mps"
            subprocess.run([sys.executable, "-c", f"import torch; assert torch.{device}.is_available()"], check=True)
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
    if args.action == "run":
        with file_lock(args.output / ".summary.lock", wait=True):
            if not collect_batch(args, reps, studies, require_complete=False):
                print("Selected arm completed. Joint summaries await both arms for every requested replicate.")


if __name__ == "__main__":
    main()
