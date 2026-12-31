# Chicago score report

Run these commands in `chicago-workstations`. The report reads saved forecasts and scores them offline. You need R, `digest`, `Rcpp`, `matrixStats` and a C++ compiler with standard thread support.

For a comparison with negative binomial models, use the [four-model scoring instructions](../four-models/CHICAGO-NB.md#compare-all-four-chicago-models). The HTML report uses a different calculation for distribution scores.

## Step 1. Choose the results to score

### One Mac

The [one-Mac launcher](README.md#formal-comparison-on-one-mac) prints the path to `index.html` after the run. To rebuild the report, give it the same output folder and profile.

```sh
Rscript --vanilla run-mac.R --profile=full --action=report --output=~/bdynets-chicago-9023/one-mac-8chains
```

To use fewer workers for reporting, add `--cores=4`.

<a id="collect-and-merge-across-hosts"></a>

### Two hosts

After fitting, run the first command on the Mac and the second on Linux. Use the same output folder and panel settings as the original run.

```sh
Rscript --vanilla mac-mini.R --profile=full --action=collect --output=~/bdynets-chicago-9023/mac-mini-8chains
Rscript --vanilla linux.R --profile=full --action=collect --output=~/bdynets-chicago-9023/linux-8chains
```

Keep each machine's complete output folder, including its chain stores, at the original location for resuming fits and later posterior review. Each collect action puts verified result files into `<output>/full/portable/full/<job>/`. Full Bayesian jobs include a `forecast` directory containing every prediction chunk. Copy each complete `portable` folder separately to the reporting machine. The example calls the copies `mac-results` and `linux-results`. Both contain a `full` folder. The original output roots work in place of the copies if both are mounted locally.

```sh
Rscript --vanilla report.R --profile=full --cores=8 \
  --mac=~/mac-results --linux=~/linux-results \
  --output=~/chicago-full-comparison
```

The output directory must be new or empty. The default panels are `smoke` for a functional test and `large` for the formal run. Pass `--panels=reference,large` when both were run at full settings. Use the exact same launcher bundle and manifest on both hosts and for reporting. For a smoke check, use `--profile=smoke` throughout, with `smoke` in place of `full` in the collection paths. Open `<output>/<panel>/index.html` after the command finishes.

## Step 2. Check that the report is complete

Open `large/index.html` in the new report folder. Start with these files before comparing methods.

| File | What to check |
| --- | --- |
| `plan.csv` | Expected jobs, seeds, data and code fingerprints |
| `jobs.csv` | Status, messages and checksums for each job. The default full run has 22 jobs. |
| `sampling.csv` | Eight chains per Bayesian model, 20,000 retained draws per chain and any convergence warnings |

Missing, failed or invalid jobs produce a partial report and a nonzero exit code. Jobs with warnings retain their forecasts. If a neural model has missing seeds, you can inspect the available scores by seed. The combined comparison includes that model once all scheduled seeds are present.

<details>
<summary>CPU limits, forecast batches and temporary storage</summary>

The scorer processes one job and one prediction chunk at a time. The default CPU limit is eight for full runs and four for smoke. `--cores=N` can lower this. The actual limit in `session.txt` also respects detected CPUs, affinity, common scheduler limits and Linux CPU quota when available. BLAS and OpenMP are limited to one thread. For each chunk, CPU threads first divide both quadrature grids over disjoint cells and then divide group sums over permutations. Each stage finishes before the next begins. There is no pool of concurrent models or chunks.

For full fits the scorer checks eight chains with 3,000 warmup and 20,000 unthinned retained iterations each. It verifies the selected 2,000 forecast IDs per chain, assigned to 100 balanced chunks with 20 forecasts per chain in each. The scorer reads the prediction files directly. It never loads the fitted chains. Only aggregate quantities persist across chunks, including per-cell probability sums, conditional mean and maximum contributions, and scalar high- and low-volume totals per month, draw and permutation. The latter use about 65 MB for the full job. Allow at least 0.5 GB of temporary disk space for the large panel's shuffle indices. They use approximately 353 MB and are removed after each job. The smoke test uses four chains with eight predictive draws each.

</details>

## Step 3. Read the results

Open `scores.csv` for one row per completed method. See `scores-by-seed.csv`, `monthly.csv`, `*-forecasts.csv` and `*-validation.csv` for details. For neural models the report averages the loss across seeds.

| Measure | Interpretation |
| --- | --- |
| RMSE and MAE | Error in the predictive mean or submitted point forecast. Smaller is better. |
| Median MAE | Absolute error in the lower predictive count median |
| Bias | Forecast minus observation. Positive values indicate overprediction. |
| CRPS, NLPD and IS95 | Continuous ranked probability score, negative log predictive density and 95% interval score. Smaller is better. |
| Coverage | Compare with 0.95 and read alongside interval width. |

Methods that supply only point forecasts have no distribution scores.

<details>
<summary>How the report computes distribution scores and handles numerical problems</summary>

The quick launcher omits distribution scores for full Bayesian jobs. It uses simulated counts and rates for the shorter profiles. The merged report integrates the Poisson distribution over Gaussian log rates for each selected GLS or RE-GLS draw. The report combines probability sums over all chunks before computing scores and quantiles.

It compares two quadrature resolutions and bounds the CRPS tail above 127. For a predictive count X, the omitted squared survival sum is at most Pr(X > 128) times the expected positive part of X − 128. Each factor is bounded by splitting the rate at 64, using Poisson domination below that threshold and lognormal probabilities and first moments above it. CRPS uses the midpoint of this tail range.

The report stops scoring a job when the probability calculations fail. `quad_error` gives the largest change in an individual count mass. `crps_width` measures the widest tail bound. The code reports infinite plug-in NLPD for a zero probability at an observed count. An extreme Poisson fit with a rate above 10⁸ keeps its point results and leaves distribution scores blank. No individual site is removed.

A lasso path failing the original finite KKT tolerance of 0.0001 receives a second L-BFGS-B pass at each penalty on that site's affected path. It uses the original observations, objective, penalty grid, inner selection rule and final tolerance. `*-kkt-recovery.csv` records any such numerical recovery. A second failure leaves that benchmark failed.

</details>

### Paired comparisons and network totals

`paired.csv` gives each GLS method minus each available comparator for finite paired metrics. The 95% percentile ranges use 5,000 circular three-month block resamples with all sites together, seed 982202. Every loss including RMSE is recomputed for each sample and seed before averaging. The ranges describe 12 months of sensitivity conditional on the fits and scheduled seeds. The larger graph overlaps the earlier Chicago confirmation year and geography.

`groups.csv` compares synchronized network, high-volume and low-volume totals to 20 shuffled controls, seed 9012001. High means above the median training site mean. Each shuffle independently permutes the draw labels at each site, keeping the permutation fixed over months. This preserves every marginal ensemble and removes synchronization across sites, including dependence from common effects and parameter uncertainty. `group-ranges.csv` contains paired block ranges for these differences and for RE-GLS minus GLS. `*-group-draw-scores.csv` has per-month records, with replicate 0 indicating synchronization. Only the Bayesian fits have joint count draws. The total point scores use the same valid sites for all methods.

### Checking inference

Read `sampling.csv` before using the forecasts. Scalar diagnostics, conditional discount log odds and effective lag averages and temporal variation share the continuous threshold. For full runs the maximum Rhat is 1.01 and minimum bulk and tail ESS are 400 and 200. The discrete diagnostic checks cumulative indicators separately and flags undefined statistics, absent switches in any chain, high Rhat or low ESS. Inspect `*-continuous.csv`, `*-splits.csv`, `*-occupancy.csv`, `*-chains.csv` and `*-package-diagnostics.csv` to identify the problem. Smoke runs always carry warnings.

Peak share is the largest single-draw fraction of any forecast mean. The report flags a fraction at least 0.5, a chain RMSE spread above 5% of pooled RMSE or a CRPS tail bound wider than 0.00001. The merged score verifies that chain contributions and the conditional Gaussian moments reproduce the saved predictions. These diagnostics are screening checks. A favorable ranking alone cannot establish convergence.
