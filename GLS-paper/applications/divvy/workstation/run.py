"""Run the Divvy summer benchmark from any working directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import venv

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--smoke", action="store_true", help="exercise all methods with reduced budgets")
parser.add_argument("--matched-refits", action="store_true", help="also refit GLSS on the two later August cutoffs")
opts = parser.parse_args()
out = opts.output.resolve()
out.mkdir(parents=True, exist_ok=True)
mode = "smoke" if opts.smoke else "full"
seeds = [20260911] if opts.smoke else list(range(20260911, 20260916))
benchmark = root.parents[2] / "experiments/directed-grid/benchmarks"
files = [*root.glob("*.R"), *root.glob("*.py"), *root.glob("*.zip"), root/"bdynets-source.tar.gz",
         benchmark/"run_deep_benchmarks.py", benchmark/"external/Graph-WaveNet/model.py",
         benchmark/"sa_pgss_filter.R"]
spec = {"mode": mode, "matched_refits": opts.matched_refits, "seeds": seeds, "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}}
manifest = out/"configuration.json"
if manifest.exists() and json.loads(manifest.read_text()) != spec:
    sys.exit("Data, scripts or mode changed. Choose a fresh output directory.")
manifest.write_text(json.dumps(spec,indent=2))
lib = out/"R-library"
lib.mkdir(exist_ok=True)
env = dict(os.environ, R_LIBS=str(lib)+os.pathsep+os.environ.get("R_LIBS",""),
           OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
subprocess.run(["Rscript",root/"setup.R",root,lib],check=True,env=env)
python = sys.executable
if subprocess.run([python,"-c","import torch,pandas,numpy"],capture_output=True).returncode:
    vdir = out/"python-env"
    venv.EnvBuilder(with_pip=True).create(vdir)
    python = str(vdir/("Scripts/python.exe" if os.name=="nt" else "bin/python"))
    subprocess.run([python,"-m","pip","install","torch","numpy","pandas"],check=True)

def stage(folder, name, command):
    folder.mkdir(parents=True,exist_ok=True)
    done = folder/(name+".done")
    if done.exists():
        return
    print(f"Running {folder.name}/{name}",flush=True)
    with (folder/(name+".log")).open("a") as log:
        subprocess.run(command,cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    done.touch()

stage(out/"counts","count-benchmarks",["Rscript",root/"counts.R",root])
for arm in ["reference","no_recent"]:
    folder=out/arm
    stage(folder,"glss",["Rscript",root/"glss.R",root,arm,mode,"1"])
    if opts.matched_refits:
        for block in (2,3):
            stage(folder/f"block-{block}","glss",["Rscript",root/"glss.R",root,arm,mode,str(block)])
    for model in (["Graph-WaveNet","STGCN"] if arm=="reference" else ["Graph-WaveNet"]):
        for seed in seeds:
            stage(folder,f"{model}-{seed}",[python,root/"neural.py",model,str(seed),arm,mode])
subprocess.run([python,root/"score.py",out],check=True)
