# Divvy route histories and weekday forecasts

This directory contains the replication workflow for the 24-route study. Run the commands below from the repository root, the directory containing both `GLS-paper` and `bdynets`. A source-only distribution with the same layout also works. Read [the experimental design](DESIGN.md) for the scientific questions, targets, historical comparisons and interpretation.

## Three methods, two parent fits per task

| Order | Task | GLS | Adaptive GLS | GLSS |
|---|---|---|---|---|
| 1 | Annual smoothing | annual-gls | annual-adaptive | Project annual GLS draws with DSS. |
| 2 | Three hours ahead | 3h-gls | 3h-adaptive | Reuse GLS under the frozen full-support decision. |
| 3 | Direct 24 hours ahead | 24h-gls | 24h-adaptive | Use the same full-support decision. |

There are six MCMC jobs. The two forecast rows labeled GLSS are aliases of their GLS parent. No additional model family or external competitor runs. The launcher uses the package in this checkout, including its compiled kernels. Keep the checkout revision and the run directories fixed during a run.

## One-command batch

From the repository root on macOS or Linux, use this command for the publication queue.

~~~sh
bash GLS-paper/tools/divvy-batch.sh publication
~~~

The batch runs in the foreground. It verifies setup, installs missing dependencies, checks the panel and rebuilds the historical audit. It then runs the annual, three-hour and day-ahead fits sequentially, exports the compact results and renders the report. Keep the machine awake. Repeat the same command to resume. The batch deliberately continues through all three stages. For manual review after each stage, use the commands below.

The optional second argument is a results directory and the third is a worker limit. Defaults are `results/divvy-study` under the checkout and ten workers. Use `DIVVY_LIBRARY` to choose a shared library. Reuse the same revision, library and results directory when resuming.

## Prepare once

Use R 4.1 or later, C/C++17 build tools compatible with R, and Pandoc for the HTML report. R 4.6.0 on macOS arm64 was used for the pilot. By default the driver shares the installation managed by `GLS-paper/setup_environment.R` in the R user library. If that setup has already succeeded, skip the setup command below. Repeating setup reuses a verified build. Omit `--install-deps=yes` to require preinstalled dependencies. The last three commands check the data and forecast origins, rebuild historical tables and print the proposed schedule without fitting.

~~~sh
driver=GLS-paper/tools/divvy-study.R
out="$PWD/results/divvy-study"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1

Rscript --vanilla "$driver" --action=setup --install-deps=yes --results-dir="$out"
Rscript --vanilla "$driver" --action=check --results-dir="$out"
Rscript --vanilla "$driver" --action=audit --results-dir="$out"
Rscript --vanilla "$driver" --action=plan --profile=publication --results-dir="$out"
~~~

Changing `out` does not require another installation. To keep an isolated R library, pass the same `--library=/absolute/path` to setup and subsequent commands. Earlier runs with a `library/divvy-source.rds` marker under their results parent still use their original library. A build with changed package sources or a different R runtime needs setup again. Keep a matching checkout to resume prior jobs.

Choose a fast local SSD for `out`. A rough extrapolation from the pilot gives about 40 GiB for all six publication draw archives. Allow additional space for checkpoints, scratch memory and exports. All fitting inputs are in the repository. No private credentials, external MCMC disk or GPU are needed for fresh fits. Use a checkout with Git line endings unchanged, for example `git -c core.autocrlf=false clone ...`. The archived CSVs have exact byte checksums.

## Run only the desired stage

For a small end-to-end check on a development machine, run the pilot with four chain workers. The same driver works on a Mac mini or a Linux workstation.

~~~sh
Rscript --vanilla "$driver" --action=run --profile=pilot --jobs=all --cores=4 --results-dir="$out"
Rscript --vanilla "$driver" --action=report --profile=pilot --results-dir="$out"
~~~

For a new publication analysis, run the stages in order. Review the partial report after the annual jobs. A run with a large iteration budget can still give unreliable posterior probabilities.

~~~sh
Rscript --vanilla "$driver" --action=run --profile=publication --jobs=annual --cores=10 --results-dir="$out"
Rscript --vanilla "$driver" --action=report --profile=publication --results-dir="$out"
~~~

Continue with the forecast jobs in the same environment.

~~~sh
Rscript --vanilla "$driver" --action=run --profile=publication --jobs=3h --cores=10 --results-dir="$out"
Rscript --vanilla "$driver" --action=run --profile=publication --jobs=24h --cores=10 --results-dir="$out"
Rscript --vanilla "$driver" --action=report --profile=publication --results-dir="$out"
~~~

For a single uninterrupted queue, use `--jobs=all` instead of the three run commands. For individual jobs use e.g. `--jobs=annual-gls` or `--jobs=3h-adaptive,24h-adaptive`. The subsets `gls` and `adaptive` run only the three corresponding parent jobs. Jobs run sequentially. The worker limit controls simultaneous chains and can be reduced without changing the chain count. Repeat the identical command after interruption to resume. Using `--action=report` without `--jobs` always lists all six jobs, including missing ones.

| Profile | Chains | Iterations per chain | Warm-up | Forecast draws | Checkpoint interval |
|---|---:|---:|---:|---:|---:|
| smoke | 4 | 24 | 12 | 24 | 6 |
| pilot | 4 | 240 | 120 | 240 | 40 |
| diagnostic | 4 | 3,000 | 1,500 | 800 | 100 |
| publication | 10 | 50,000 | 25,000 | 4,500 | 100 |

Profiles are independent. No thinning is applied. All posterior draws are retained in chunks to support chain and projection checks. A completed job validates its compact output on reuse. Resume of an unfinished job also verifies the package checkpoint manifest, runtime and committed draw chunks. Keep the original draws and checkpoints on the fitting machine. The package records its control settings and the driver stores per-job session information and signatures. Exact Monte Carlo draws can differ with the runtime and numerical libraries.

## Read and transfer results

Open `$out/publication/report/Divvy.html` or its pilot counterpart. The report checks the supplied job identities, hashes and forecast alignments. It never starts a fit. Historical tables stay under `history/`. Look at the following files in the profile's report directory.

- `jobs.csv`, `cost.csv`, `acceptance.csv`, `diagnostics.csv`, `chain_segments.csv` and `discount_occupancy.csv` describe completion, computational effort and the chain behavior.
- `contrasts.csv`, `by_chain.csv`, `monthly.csv` and `edges.csv` distinguish the focal route and the wider network. For the reversal indicator, the mean is the sampled event fraction. Its binary quantiles do not quantify uncertainty in the probability.
- `dss_path.csv`, `dss_support.csv`, `dss_terms.csv`, `dss_chain.csv` and `dss_sensitivity.csv` record the projection and its limitations. The support table includes own histories.
- `forecasts.csv`, `scores.csv`, `chain_scores.csv`, `prediction_check.csv` and `paired.csv` give joint time and route keys, predictions and losses. In scores, chain 0 denotes a mixture with equal numbers of draws per chain.

To split work, install the same source on both machines. Assign non-overlapping job sets. Each machine can return its verified compact results, for example for the annual jobs.

~~~sh
Rscript --vanilla "$driver" --action=export --profile=publication --jobs=annual --results-dir="$out"
~~~

On the receiving machine unpack each returned archive into a different directory, keeping the profile and job subdirectories. Run setup there once and merge, for example with `--action=report --profile=publication --from=return-A,return-B --results-dir="$out"`. Duplicate jobs are rejected. The output lists any missing jobs. Use `--library` to specify an existing study library when the results directory changes. Transferred summaries support reporting. Further posterior calculations require the original retained draws.

## Historical evidence

The audit uses the checked-in panel and frozen outputs. It validates original time keys and six lag columns, recomputes GLS point errors and count interval summaries, and imports saved log scores, adaptive pilot scores and competitor aggregates. This is a reconstruction of the archived tables. The fresh run above re-estimates the models using the current code.

Only to inspect the original annual posterior, a machine holding the historical `annual-gls` directory can run the following optional command. Use an empty `historical-replay` destination. It verifies the 450-draw export before reading all 250,000 retained draws. Historical raw chains are not distributed through the repository.

~~~sh
Rscript --vanilla "$driver" --action=replay --archive="/path/to/annual-gls" --results-dir="$out"
~~~
