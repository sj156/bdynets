# Divvy route histories and weekday forecasts

The [Divvy driver](../../../tools/divvy-study.R) analyzes 24 Chicago bicycle routes. It fits GLS and adaptive GLS for each of three tasks and derives GLSS from vanilla GLS. The [experimental design](DESIGN.md) explains the forecast origins, seasonal contrasts and selection rules.

## Setup

Run from the repository root, which contains `GLS-paper/` and `bdynets/`. Complete the [shared setup](../../../README.md#install-from-github) once per machine. It uses R 4.1 or later and C/C++17 build tools. HTML reports also need Pandoc.

```sh
Rscript --vanilla GLS-paper/setup_environment.R
```

Skip this step if the current checkout already has a verified build. For an isolated installation, pass the same absolute `--library=...` to setup and each driver command.

The driver reads the two small data archives and lag history directly from the checkout. No manual extraction or results export is required. Preserve Git line endings because the input checks use exact byte hashes.

## Run the pilot

```sh
RESULTS="$PWD/results/divvy-study"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1

Rscript --vanilla GLS-paper/tools/divvy-study.R --action=check --profile=pilot --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=plan --profile=pilot --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=run --profile=pilot --jobs=all --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=report --profile=pilot --results-dir="$RESULTS" --cores=1
```

Open `$RESULTS/pilot/reports/Divvy.html`. The pilot checks execution, forecast timing and diagnostic output. Short chains cannot establish convergence. Use `--action=check` for the fixed inputs. A plan with an explicit results directory writes `plan-pilot.csv` without fitting.

## Run the full study

Use `--profile=publication`. Allow roughly 40 GiB for draws across all six fits, based on the pilot, plus space for checkpoints and temporary files.

```sh
RESULTS="$PWD/results/divvy-study"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1

Rscript --vanilla GLS-paper/tools/divvy-study.R --action=check --profile=publication --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=plan --profile=publication --results-dir="$RESULTS" --cores=10
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=run --profile=publication --jobs=all --results-dir="$RESULTS" --cores=10
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=report --profile=publication --results-dir="$RESULTS" --cores=1
```

Open `$RESULTS/publication/reports/Divvy.html`. The driver runs the jobs sequentially. The core budget limits simultaneous chains within a job.

## Three methods, two parent fits per task

| Order | Task | GLS | Adaptive GLS | GLSS |
|---|---|---|---|---|
| 1 | Annual smoothing | annual-gls | annual-adaptive | Project annual GLS draws with DSS. |
| 2 | Three hours ahead | 3h-gls | 3h-adaptive | Reuse GLS under the frozen full-support decision. |
| 3 | Direct 24 hours ahead | 24h-gls | 24h-adaptive | Use the same full-support decision. |

Use `--jobs=all` with the run action to fit the six jobs in order. Both forecast tasks retain the full GLS network under the frozen validation decision. Their GLSS rows therefore reproduce the GLS forecasts. Annual smoothing uses a separate DSS reconstruction.

## Profiles and restart

| Profile | Chains | Iterations per chain | Warm-up | Forecast draws | Checkpoint interval |
|---|---:|---:|---:|---:|---:|
| smoke | 4 | 24 | 12 | 24 | 6 |
| pilot | 4 | 240 | 120 | 240 | 40 |
| diagnostic | 4 | 3,000 | 1,500 | 800 | 100 |
| publication | 10 | 50,000 | 25,000 | 4,500 | 100 |

Repeat the same run command to resume. Keep the revision, library and absolute results path fixed. Profiles are independent. No thinning is applied. All posterior draws are retained in chunks to support chain and projection checks. A completed job validates its compact output on reuse. Resume of an unfinished job also verifies the package checkpoint manifest, runtime and committed draw chunks. Keep the original draws and checkpoints on the fitting machine. The package records its control settings and the driver stores per-job session information and signatures. Exact Monte Carlo draws can differ with the runtime and numerical libraries.

### Run only the desired stage

For staged review, run `--jobs=annual` first, inspect the report, then repeat with `--jobs=3h` and `--jobs=24h`. A run can also select a parent family (`gls` or `adaptive`) or specific job IDs such as `3h-adaptive,24h-adaptive`. Leave `--jobs` off the report command to keep a consistent six-job scope. A partial report needs at least one verified job and lists any missing jobs.

## Read and transfer results

The report checks the supplied job identities, hashes and forecast alignments. It never starts a fit. Historical tables stay under `history/`. Look at the following files in the profile's report directory.

- `jobs.csv`, `cost.csv`, `acceptance.csv`, `diagnostics.csv`, `chain_segments.csv` and `discount_occupancy.csv` describe completion, computational effort and the chain behavior.
- `contrasts.csv`, `by_chain.csv`, `monthly.csv` and `edges.csv` distinguish the focal route and the wider network. For the reversal indicator, the mean is the sampled event fraction. Its binary quantiles do not quantify uncertainty in the probability.
- `dss_path.csv`, `dss_support.csv`, `dss_terms.csv`, `dss_chain.csv` and `dss_sensitivity.csv` record the projection and its limitations. The support table includes own histories.
- `forecasts.csv`, `scores.csv`, `chain_scores.csv`, `prediction_check.csv` and `paired.csv` give joint time and route keys, predictions and losses. In scores, chain 0 denotes a mixture with equal numbers of draws per chain.

### Optional transfer

Use the same revision on both machines and assign non-overlapping job sets. Copy the compact job directories with their profile hierarchy intact. The optional export action can also package a completed stage.

```sh
RESULTS="$PWD/results/divvy-study"
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=export --profile=publication --jobs=annual --results-dir="$RESULTS" --cores=1
```

Place each return in a separate directory. Unpack exported files there if necessary. On the receiving machine, run the report with `--from=/path/to/return-A,/path/to/return-B` and a separate `--results-dir`. Duplicate jobs are rejected. Further posterior calculations require the original draws.

### Optional batch launcher

On macOS or Linux, `bash GLS-paper/tools/divvy-batch.sh publication` runs setup, checks, all three stages, export and reporting in the foreground. The optional second and third arguments set the results directory and worker limit. Set `DIVVY_LIBRARY` for a custom library. The direct R commands above skip export.

## Historical evidence

The audit uses the checked-in panel and frozen outputs. It validates original time keys and six lag columns, recomputes GLS point errors and count interval summaries, and imports saved log scores, adaptive pilot scores and competitor aggregates. This is a reconstruction of the archived tables. The fresh run above re-estimates the models using the current code.

The report rebuilds the audit automatically. To run the audit on its own, use the following command.

```sh
RESULTS="$PWD/results/divvy-study"
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=audit --profile=publication --results-dir="$RESULTS" --cores=1
```

The historical annual posterior is available only on machines holding the original `annual-gls` directory. For an optional replay, use an empty `historical-replay` destination. This command verifies the 450-draw export before reading all 250,000 retained draws.

```sh
RESULTS="$PWD/results/divvy-study"
Rscript --vanilla GLS-paper/tools/divvy-study.R --action=replay --archive="/path/to/annual-gls" --results-dir="$RESULTS"
```
