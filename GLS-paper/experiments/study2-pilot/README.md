# Experiment 2 · 240-fit directed-grid pilot

The design estimates the effects of graph information, shared shrinkage and time variation on the same simulated panels. Each of ten replicates has four panels. All six models use each panel once. The previous Study 2 signal and paired-grid experiments keep their own launchers and results.

## On a second machine

Unpack a fresh copy of the bundle on local storage. Use R 4.1 or later with build tools for C and C++17. Run from its root. Setup verifies the SHA-256 manifest and installs the bundled source in a private library. It uses installed dependencies by default. If any are missing, add `--install-deps=yes` to setup to obtain them from CRAN. Compare `versions.csv` with the host versions before running. Cross-machine combination requires matching bdynets, BayesLogit, posterior and Rcpp versions. Keep this installation in place for resume.

```sh
P=GLS-paper/tools/study2-pilot-machine.R
ROOT="$PWD/results"
Rscript --vanilla "$P" --action=setup
Rscript --vanilla "$P" --action=plan --cores=12
Rscript --vanilla "$P" --action=run --profile=smoke --case=partial --cores=4 --data-root="$PWD/inputs" --results-dir="$ROOT"
Rscript --vanilla "$P" --action=report --profile=smoke --case=partial --data-root="$PWD/inputs" --results-dir="$ROOT"
```

Smoke uses 24 iterations per chain and retains 12. It checks execution only. It uses the same full-size panels. For an independent pilot run, assign nonoverlapping replicate ranges to machines. For example, use 1 through 5 on one and 6 through 10 on the other. A single machine can use 1 through 10. Keep the four scenarios together within each replicate. The following runs only the first half.

```sh
REPS=1:5
Rscript --vanilla "$P" --action=run --profile=pilot --replicate="$REPS" --cores=12 --min-free-gib=16 --data-root="$PWD/inputs" --results-dir="$ROOT"
Rscript --vanilla "$P" --action=report --profile=pilot --replicate="$REPS" --data-root="$PWD/inputs" --results-dir="$ROOT"
```

Run the same command in place to resume. Controls also accept `--case=static,partial`, `--model=M3,M4`, `--workers=1`, `--checkpoint-every=250` and `--retention=compact|full`. Each job has four chains. Twelve compute cores give three simultaneous fits, with one numerical thread per chain. Reduce workers for lower peak memory. A pilot fit retains 10,000 draws per chain after 5,000 warmup steps. Scoring loads all four chains for one fit per worker. Allow several GiB per worker for scoring. The guard checks available storage before a fit and after each checkpoint. Falling below the threshold stops work with a resumable record. The threshold is a trigger, not a reserved allocation. Default is 12 GiB for pilot runs. The machine needs space for in-flight fits even in compact mode.

The default compact mode verifies scores, link summaries, forecasts, diagnostics and checkpoint indices on disk before retiring the verified draw chunks from a completed job. It keeps the last sampler snapshots and provenance. Recomputing unrecorded posterior quantities requires refitting. Use full retention only with ample space. Use the same profile, retention policy and checkpoint interval for local reporting and resume. A changed sampler, panel or installation needs a fresh run location. Report mode reads existing results and writes CSVs under `study2-pilot/pilot/reports`. Add `--html=yes` with rmarkdown, knitr and Pandoc installed.

## Collect compact returns

Return each machine's `study2-pilot/pilot/CASE/rep-NNN/MODEL/{job.rds,result.rds}` tree in a separate root. The collector uses the common frozen inputs and verifies panel identities, model settings, package sources, dependency versions, RNG, result hashes and replicate keys. It rejects overlapping jobs and records runtime differences. Each host keeps its own checkpoints and library.

```sh
Rscript --vanilla GLS-paper/tools/study2-pilot-collect.R --root=/returns/A --root=/returns/B --data-root="$PWD/inputs" --output="$PWD/review"
```

The output includes job and diagnostic tables, model means, all nine paired differences, link-level decision scores and host records. Missing jobs stay visible. Paired SEs use only matched within-panel differences across independent replicates and report finite denominators. A completed fit can still have mixing warnings.

## Models and estimands

| Models | Coefficients | Local scales |
| --- | --- | --- |
| M1, M2 | Static | One per pair |
| M3, M4 | Rank one | Independent for level and loading |
| M5, M6 | Rank one | Shared within a pair |

Even-numbered models use the graph Laplacian correlation. Odd-numbered models preserve the original diagonal scores and set every cross-link score to the off-diagonal mean without rescaling. All models learn one affinity strength and global scale, use all 576 pairs, and have independent series intercepts and Fourier coefficients. Dynamic models use a relative loading scale of 1/4. Contrast even minus odd within a row for graph information, M5 minus M3 and M6 minus M4 for sharing, M3 minus M1 and M4 minus M2 for dynamics. M6 minus M1 and M6 minus M2 give combined effects.

The grid has 24 directed segments and 24 persistent self-lags. Each replicate uses 20 cross-links at mixed distances (8 one-hop, 8 two-hop, 4 distant). The counts share the same support, coefficients' signs, starting observations, calendar effects and Poisson uniforms across the four cases. The counts themselves can differ. A common period-450 sine is centered and scaled to unit RMS over training. Each active cross-link has training RMS 0.15 in generator units. Equal total persistent and dynamic energies in the three changing cases isolate different degrees of overlap.

| Case | Persistent only | Dynamic only | Both |
| --- | ---: | ---: | ---: |
| static | 20 | 0 | 0 |
| complete | 0 | 0 | 20 |
| partial | 5 | 5 | 10 |
| disjoint | 10 | 10 | 0 |

Recovery uses the training-standardized log-lag scale. Training, validation and rolling one-step test windows have 720, 180 and 900 periods. The posterior screen selects a cross-link when the probability its training RMS exceeds 0.01 is above one half. The dynamic screen applies this rule to centered RMS. Average precision uses all ranks and handles ties jointly. Component rankings use the mean and centered RMS of the posterior mean path. Co-movement error compares temporal covariances of active cross-link trajectories. Pointwise active coefficient intervals use at most 2,000 chain-balanced draws. DSS is a separate predictive decision selected using the paired one-SE rule on validation loss. Diagnostics include invariant total effects, overall and centered amplitudes, and network RMS. Thresholds are rank-normalized R-hat at most 1.01 and bulk ESS at least 400. Inspect coverage and widths alongside forecast error.

## From the repository checkout

Install the matching source using `R CMD INSTALL bdynets` in a dedicated R library. Run `Rscript --vanilla GLS-paper/tools/study2-pilot.R --action=plan`. Use the same options as above with this launcher. Without a separate data root, `--action=data --results-dir=PATH` generates and verifies the 40 panels. The run action also prepares missing panels. For a new transfer, use `Rscript --vanilla GLS-paper/tools/study2-pilot-bundle.R --data-root=PATH --bundle=NEW_FOLDER`. The standalone bundle already includes frozen panels. The tests in this directory exercise design, metrics, checkpoint continuation, reporting and collection.
