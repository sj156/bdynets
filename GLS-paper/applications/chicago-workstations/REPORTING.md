# Chicago score report

The report scores completed jobs offline on one computer. It needs R, the R packages `digest`, `Rcpp` and `matrixStats`, and a working C++ toolchain with standard threads for the included probability integration routine. It reads verified forecasts and does no fitting or simulation of new outcomes. The smoke profile tests the software only.

## One Mac

`run-mac.R` runs the workload partitions and then produces a report in a new directory on the same computer. Its final line gives the path to `index.html`. To score existing results again with no fitting, use the same output location and profile.

```sh
Rscript --vanilla run-mac.R --profile=full --action=report --output=~/bdynets-chicago/one-mac
```

To set a smaller scoring budget directly, pass the same output root to both `--mac` and `--linux` in the next section. These options identify the two job lists even when both ran on one machine.

## Collect and merge across hosts

Run each host's collection command after its scheduled jobs have completed. Use the original output root and panel flags for that machine.

```sh
Rscript --vanilla mac-mini.R --profile=full --action=collect --output=~/bdynets-chicago/mac-mini
Rscript --vanilla linux.R --profile=full --action=collect --output=~/bdynets-chicago/linux
```

Keep each machine's complete output folder, including its chain stores, at the original location for resuming fits and later posterior review. Each collect action puts verified result files into `<output>/full/portable/full/<job>/`. Full Bayesian jobs include a `forecast` directory containing every prediction chunk. Copy each complete `portable` folder separately to the reporting machine. The example calls the copies `mac-results` and `linux-results`. Both contain a `full` folder. The original output roots work in place of the copies if both are mounted locally.

```sh
Rscript --vanilla report.R --profile=full --cores=10 \
  --mac=~/mac-results --linux=~/linux-results \
  --output=~/chicago-full-comparison
```

The output directory must be new or empty. Default panels are `smoke` for smoke, `reference` for pilot and `large` for full. Pass `--panels=reference,large` when both were run at full settings. Use the exact same launcher bundle and manifest on both hosts and for reporting. For a smoke check, use `--profile=smoke` throughout, with `smoke` in place of `full` in the collection paths. Open `<output>/<panel>/index.html` after the command finishes.

## Processing limits

The scorer processes one job and one prediction chunk at a time. The default CPU limit is ten for full runs and four for smoke and pilot. `--cores=N` can lower this. The actual limit in `session.txt` also respects detected CPUs, affinity, common scheduler limits and Linux CPU quota when available. BLAS and OpenMP are limited to one thread. For each chunk, CPU threads first divide both quadrature grids over disjoint cells and then divide group sums over permutations. Each stage finishes before the next begins. There is no pool of concurrent models or chunks.

For full fits the scorer checks ten chains with 3,000 warmup and 20,000 unthinned retained iterations each. It verifies the selected 2,000 forecast IDs per chain, assigned to 100 balanced chunks with 20 forecasts per chain in each. The scorer reads the prediction files directly. It never loads the fitted chains. Only aggregate quantities persist across chunks, including per-cell probability sums, conditional mean and maximum contributions, and scalar high- and low-volume totals per month, draw and permutation. The latter use about 81 MB for the full job. Allow at least 0.5 GB of temporary disk space for the large panel's shuffle indices. They use approximately 442 MB and are removed after each job. The smaller smoke and pilot profiles each fit four chains and hold at most 100 predictive draws per chain.

## Reading the results

- `plan.csv` records the expected seeds, data and code fingerprints. `jobs.csv` in each panel directory lists per-job digest, status and messages. Missing, failed or invalid jobs produce a partial report and a nonzero exit. Scores from a neural method with missing seeds remain available individually and are excluded from the combined method comparison until every scheduled seed is present. Warning rows keep their forecasts. Inspect these before interpreting any ranking.
- `scores.csv` contains one row per completed method. `scores-by-seed.csv`, `monthly.csv`, `*-forecasts.csv` and `*-validation.csv` provide detail. Neural entries average the submitted losses over seeds. RMSE and MAE use the predictive mean or submitted point. Median MAE uses the lower predictive count median. Bias equals forecast minus observation. Smaller continuous ranked probability score (CRPS), negative log predictive density (NLPD) and 95% interval score (IS95) are better. Nominal coverage is 0.95. Point-only entries have no distribution scores.
- The quick launcher omits distribution scores for full Bayesian jobs. It uses simulated counts and rates for the shorter profiles. The merged report integrates the Poisson distribution over Gaussian log rates for each selected GLS or RE-GLS draw. The report combines probability sums over all chunks before computing scores and quantiles. It compares two quadrature resolutions and bounds the CRPS tail above 127. For a predictive count X, the omitted squared survival sum is at most Pr(X > 128) times the expected positive part of X − 128. Each factor is bounded by splitting the rate at 64, using Poisson domination below that threshold and lognormal probabilities and first moments above it. CRPS uses the midpoint of this tail range. The report stops scoring a job when the probability calculations fail. `quad_error` gives the largest change in an individual count mass. `crps_width` measures the widest tail bound. The code reports infinite plug-in NLPD for a zero probability at an observed count. An extreme Poisson fit with a rate above 10⁸ keeps its point results and leaves distribution scores blank. No individual site is removed.
- A lasso path failing the original finite KKT tolerance of 0.0001 receives a second L-BFGS-B pass at each penalty on that site's affected path. It uses the original observations, objective, penalty grid, inner selection rule and final tolerance. `*-kkt-recovery.csv` records any such numerical recovery. A second failure leaves that benchmark failed.
- `paired.csv` gives each GLS method minus each available comparator for finite paired metrics. The 95% percentile ranges use 5,000 circular three-month block resamples with all sites together, seed 982202. Every loss including RMSE is recomputed for each sample and seed before averaging. The ranges describe 12 months of sensitivity conditional on the fits and pilot or full seed schedules. The larger graph overlaps the earlier Chicago confirmation year and geography.
- `groups.csv` compares synchronized network, high-volume and low-volume totals to 20 shuffled controls, seed 9012001. High means above the median training site mean. Each shuffle independently permutes the draw labels at each site, keeping the permutation fixed over months. This preserves every marginal ensemble and removes synchronization across sites, including dependence from common effects and parameter uncertainty. `group-ranges.csv` contains paired block ranges for these differences and for RE-GLS minus GLS. `*-group-draw-scores.csv` has per-month records, with replicate 0 indicating synchronization. Only the Bayesian fits have joint count draws. The total point scores use the same valid sites for all methods.

## Checking inference

Read `sampling.csv` before using the forecasts. Scalar diagnostics, conditional discount log odds and effective lag averages and temporal variation share the continuous threshold. For full runs the maximum Rhat is 1.01 and minimum bulk and tail ESS are 400 and 200. For pilot runs the thresholds are 1.05, 100 and 100. The discrete diagnostic checks cumulative indicators separately and flags undefined statistics, absent switches in any chain, high Rhat or low ESS. Inspect `*-continuous.csv`, `*-splits.csv`, `*-occupancy.csv`, `*-chains.csv` and `*-package-diagnostics.csv` to identify the problem. Smoke runs always carry warnings.

Peak share is the largest single-draw fraction of any forecast mean. The report flags a fraction at least 0.5, a chain RMSE spread above 5% of pooled RMSE or a CRPS tail bound wider than 0.00001. The merged score verifies that chain contributions and the conditional Gaussian moments reproduce the saved predictions. These diagnostics are screening checks. A favorable ranking alone cannot establish convergence.
