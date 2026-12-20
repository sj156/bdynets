"""Refit the frozen 24-link rolling experiment in a new output directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--revisions", type=Path, required=True)
parser.add_argument("--python", required=True)
parser.add_argument("--model", required=True)
args = parser.parse_args()
rev = args.revisions.resolve()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=False)
short = "2026-12-01-divvy-short-rolling"
learned = "2026-12-01-divvy-glss-learned-tau"
for item in ["2026-11-06-rcpp", "2026-11-30-study1-delays", "2026-12-01-divvy-graph-wavenet"]:
    (out/item).symlink_to((rev/item).resolve(strict=True), target_is_directory=True)
for folder, files in [(short, ["glss.R","wave.py","compare.R"]), (learned, ["fit.R","score.R"]), ("2026-12-01-divvy-consistency/wavenet", ["fit.py"])]:
    (out/folder).mkdir(parents=True)
    for name in files:
        shutil.copy2(rev/folder/name, out/folder/name)

def run(cmd, log):
    with (out/log).open("w") as stream:
        subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, check=True)

def glss():
    for arm in ["seasonal-clock","history-clock"]:
        run(["Rscript","--vanilla",out/learned/"fit.R",arm,"3"], f"{arm}-fit.log")
    run(["Rscript","--vanilla",Path(__file__).with_name("select-short.R").resolve(),out/learned], "april-selection.log")
    for arm in ["seasonal-clock","history-clock"]:
        run(["Rscript","--vanilla",out/short/"glss.R",arm], f"{arm}-forecast.log")

def wave(arm,seed):
    run([args.python,out/short/"wave.py",arm,str(seed),args.model], f"{arm}-{seed}.log")

with ThreadPoolExecutor(max_workers=7) as pool:
    jobs = [pool.submit(glss)]
    for arm in ["daily-weekly","recent-daily-weekly"]:
        for seed in range(20260904,20260907):
            jobs.append(pool.submit(wave,arm,seed))
    for job in jobs:
        job.result()
run(["Rscript","--vanilla",out/short/"compare.R"], "comparison.log")
run(["Rscript","--vanilla",Path(__file__).with_name("primary.R").resolve(),out], "primary.log")
app = Path(__file__).resolve().parent
for arm in ["seasonal-clock","history-clock"]:
    run(["Rscript","--vanilla",app/"horizons.R",out,arm],f"{arm}-horizons.log")
run([args.python,app/"horizons.py",out,args.model],"wave-horizons.log")
run(["Rscript","--vanilla",app/"compare-horizons.R",out],"horizon-comparison.log")
