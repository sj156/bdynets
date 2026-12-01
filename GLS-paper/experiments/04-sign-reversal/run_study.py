"""Run and resume the four-strength sign-reversal study from a downloaded checkout."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from threading import Lock


HERE = Path(__file__).resolve().parent
CASES = ("rho-015", "rho-020", "rho-025", "rho-030")


@contextmanager
def exclusive(folder):
    """Protect shared downloads or one replicate. The OS releases the lock on exit."""
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / ".study4.lock").open("a+b") as lock:
        if os.name == "nt":
            import msvcrt
            if not lock.tell():
                lock.write(b"0")
                lock.flush()
            lock.seek(0)
            acquire = lambda: msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            acquire = lambda: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            acquire()
        except OSError as error:
            raise RuntimeError(f"Another run is using {folder}") from error
        yield


def invoke(command, log=None):
    command = [str(part) for part in command]
    if log is None:
        subprocess.run(command, cwd=HERE, check=True)
        return
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8") as stream:
        stream.write("\n" + " ".join(command) + "\n")
        stream.flush()
        result = subprocess.run(command, cwd=HERE, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"Exit {result.returncode} from {command[2]} (see {log})")


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_once(case, name, commands, required, dependencies, settings=()):
    """Mark completion only after every command and output succeeded."""
    logs = case / "run-logs"
    marker = logs / f"{name}.json"
    inputs = [case / "panel.rds", case / "truth.rds", *dependencies]
    identity = dict(hashes=[file_hash(path) for path in inputs], settings=list(settings))
    def complete():
        return all((case / item).is_file() and (case / item).stat().st_size > 0 for item in required)
    tag = f"{case.parent.name}/{case.name}/{name}"
    try:
        previous = json.loads(marker.read_text(encoding="utf-8"))
    except (FileNotFoundError, ValueError):
        previous = None
    if previous == identity and complete():
        print("Using", tag, flush=True)
        return
    print("Running", tag, flush=True)
    for command in commands:
        invoke(command, logs / f"{name}.log")
    if not complete():
        raise RuntimeError(f"Incomplete outputs from {tag}")
    temp = marker.with_suffix(".tmp")
    temp.write_text(json.dumps(identity), encoding="utf-8")
    temp.replace(marker)


def run_gls(case, r):
    method = "methods/gls-dynamic/"
    scripts = ["fit_gls.R", "score_gls.R", "audit_gls.R"]
    commands = [r(script, case / "panel.rds", "dynamic", "formal") for script in scripts[:2]]
    commands.append(r("audit_gls.R", case.parent, case.name))
    artifacts = ["fit.rds", "scored.rds", "pairs.csv", "validation-path.csv",
                 "scores.csv", "diagnostics.csv", "chain-signs.csv"]
    grid = HERE.parent / "directed-grid" / "paired-panel" / "scripts"
    sources = [HERE / script for script in scripts]
    sources.extend(grid / script for script in ("fit_panel.R", "study_rank_one.R", "grid_recovery.R",
                   "grid_forecast.R", "select_dss.R", "rolling_grid.c"))
    run_once(case, "gls", commands, [method + file for file in artifacts], sources)


def run_classical(case, r, solver):
    rlasso = HERE / "benchmark_lasso.R"
    run_once(case, "poisson-lasso", [r(rlasso, case)],
             ["methods/poisson-lasso/" + f for f in ("fit.rds","structural.csv","test-mean.csv","metrics.csv")]
             + ["methods/graph-wavenet/input/Y.csv", "methods/graph-wavenet/input/A.csv"], [rlasso])
    pnar = HERE / "benchmark_pnar.R"
    run_once(case, "pnar", [r(pnar, case.parent, case.name)],
             [f"methods/{method}/{file}" for method in ("pnar-1","pnar-2")
              for file in ("fit.rds","metrics.csv","test-mean.csv","fit-checks.csv")], [pnar, HERE / "study_io.R"])
    pdp = HERE / "pdp_benchmark.R"
    run_once(case, "pdp", [r(pdp, solver, case)],
             ["methods/pdp/" + f for f in ("fit-audit.rds","training-structure.csv",
              "retrospective-changepoints.csv","native-pre.csv","native-post.csv","native-support.csv")],
             [pdp, HERE / "pdp_native.cpp", HERE / "study_io.R", solver])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", nargs="?", default="plan",
                   choices=("plan","data","gls","benchmarks","score","summary","all"))
    p.add_argument("--output", type=Path, default=Path("results/sign-reversal"))
    p.add_argument("--first", type=int, default=1)
    p.add_argument("--last", type=int, default=50,
                   help="Last replicate ID, inclusive (formal study: 50; maximum: 100)")
    p.add_argument("--jobs", type=int, default=1, help="Concurrent GLS panels (3 chains each), or benchmark workers")
    p.add_argument("--parallel-reps", type=int, default=1,
                   help="Replicates to run concurrently; each has its own --jobs allowance")
    p.add_argument("--device", choices=("cpu","cuda"), default="cpu")
    p.add_argument("--rscript", default=os.environ.get("RSCRIPT","Rscript"))
    p.add_argument("--cxx", default=os.environ.get("CXX17","g++"))
    p.add_argument("--gwn-model", type=Path, default=os.environ.get("BDYNETS_GWNET_MODEL"))
    args = p.parse_args()
    if not 1 <= args.first <= args.last <= 100 or min(args.jobs, args.parallel_reps) < 1:
        p.error("Require 1 <= first <= last <= 100, jobs >= 1 and parallel-reps >= 1")
    root = args.output.resolve()
    reps = range(args.first, args.last+1)
    n = len(reps) * len(CASES)
    print(f"{len(reps)} replicates x 4 strengths = {n} panels, {3*n} GLS chains, "
          f"{7*n} paired forecasting scores; replicate IDs {args.first}..{args.last}.", flush=True)
    rep_workers = min(args.parallel_reps, len(reps))
    panel_workers = min(args.jobs, len(CASES))
    if args.action in ("all", "gls", "plan"):
        print(f"At most {rep_workers} replicate(s) x {panel_workers} panel(s) x 3 chains"
              f" = {3 * rep_workers * panel_workers} concurrent GLS chains.", flush=True)
    if args.action == "plan":
        return
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
        os.environ[key] = "1"
    rscript = shutil.which(args.rscript)
    if not rscript:
        p.error(f"Cannot find Rscript: {args.rscript}")
    def r(script, *extra):
        return [rscript, "--vanilla", HERE / script, *extra]
    summary = root / "summary" / f"rep-{args.first:03d}-{args.last:03d}"
    if args.action in ("data","all"):
        with exclusive(root / "provenance"):
            invoke(r("generate.R", root, args.first, args.last))
        if args.action == "data":
            return
    solver = root / "provenance" / ("pdp_native.exe" if os.name == "nt" else "pdp_native")
    adapter = HERE.parent / "graph_wavenet.py"
    model = args.gwn_model.resolve() if args.gwn_model else root / "provenance" / "graph-wavenet" / "model.py"
    if args.action in ("benchmarks","all"):
        if args.gwn_model and not model.is_file():
            p.error(f"Cannot find supplied Graph WaveNet model: {model}")
        with exclusive(root / "provenance"):
            build_sources = [HERE / "pdp_build.R", HERE / "pdp_native.cpp", HERE / "study_io.R"]
            if not solver.is_file() or any(f.stat().st_mtime > solver.stat().st_mtime for f in build_sources):
                with tempfile.NamedTemporaryFile(dir=solver.parent, suffix=solver.suffix, delete=False) as handle:
                    pending = Path(handle.name)
                try:
                    invoke(r("pdp_build.R", args.cxx, pending))
                    pending.replace(solver)
                finally:
                    pending.unlink(missing_ok=True)
    wave_lock = Lock()

    def run_replicate(rep):
        rep_dir = root / f"rep-{rep:03d}"
        cases = [rep_dir / case for case in CASES]
        if not all((case / "panel.rds").is_file() for case in cases):
            raise RuntimeError(f"Missing frozen panels in {rep_dir}. Run the data action first.")
        with exclusive(rep_dir):
            if args.action in ("gls","all"):
                with ThreadPoolExecutor(max_workers=panel_workers) as pool:
                    list(pool.map(lambda case: run_gls(case, r), cases))
            if args.action in ("benchmarks","all"):
                with ThreadPoolExecutor(max_workers=panel_workers) as pool:
                    list(pool.map(lambda case: run_classical(case, r, solver), cases))
                sap = HERE / "benchmark_sa_pgss.R"
                for case in cases:
                    run_once(case, "sa-pgss", [r(sap, rep_dir, args.jobs, case.name)],
                             ["methods/sa-pgss/"+f for f in ("test-mean.csv","metrics.csv","fit.rds")],
                             [sap, HERE / "study_io.R"])
                wave = HERE / "benchmark_wavenet.py"
                # Serialize WaveNet on the one device shared by all replicates.
                with wave_lock:
                    invoke([sys.executable, wave, *cases, "--adapter", adapter, "--model", model,
                            "--device", args.device, "--seed", 247000 + rep], rep_dir / "graph-wavenet.log")
            if args.action in ("score","all"):
                invoke(r("score_paper_forecasts.R", rep_dir))
        print(f"Completed {rep_dir.name} ({args.action}).", flush=True)

    if args.action != "summary":
        failures = []
        with ThreadPoolExecutor(max_workers=rep_workers) as pool:
            pending = {pool.submit(run_replicate, rep): rep for rep in reps}
            for future in as_completed(pending):
                try:
                    future.result()
                except Exception as error:
                    rep = pending[future]
                    failures.append(rep)
                    print(f"rep-{rep:03d} failed: {error}", file=sys.stderr, flush=True)
        if failures:
            raise RuntimeError(f"Incomplete replicates: {sorted(failures)}")
    if args.action in ("summary","all"):
        with exclusive(summary):
            invoke(r("summarize_replicates.R", root, args.first, args.last, summary))


if __name__ == "__main__":
    main()
