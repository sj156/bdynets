# Chicago burglary forecasts on a Mac or two workstations

## One Mac

Use a checkout containing the matching **bdynets 0.3.0.9017** sources. From the repository root, preview all 22 jobs and check dependencies with

```sh
cd GLS-paper/applications/chicago-workstations
Rscript --vanilla run-mac.R --action=check
```

A formal run starts only with an explicit run action. This command runs all methods locally, resumes matching checkpoints, then produces the integrated report. It defaults to the full profile and uses **ten cores**. The output root defaults to `~/bdynets-chicago/one-mac`. Use `--output=/absolute/path` to choose a different local disk.

```sh
Rscript --vanilla run-mac.R --action=run
```

Repeat that command with the same inputs and output path to resume. Verified jobs are reused. Each report goes into a new subdirectory under the output root. Open the printed `large/index.html` path. Use `Rscript --vanilla run-mac.R --action=report --cores=10` to regenerate just the report. The allocation can be reduced for reporting. Running `run-mac.R` without flags prints a dry plan.

## Memory, storage and cores

The full profile fits one model at a time, with **ten simultaneous chains**. Each chain uses one worker process and one numerical library thread. The program finishes sampling, then checks diagnostics, then forecasts. Results from the two workload partitions are scored sequentially. Within a stage, independent work shares up to the allocated ten cores. Jobs do not create nested worker pools. The neural benchmarks use a single CPU thread. Stop other launches on the same machine to avoid competing for resources.

- Save each chain in 100-iteration blocks. At a flush, the individual records and their packed copy together account for at most 200 retained iteration records per chain. Both are released after the write. Current sampler state, model matrices, the R runtime and ordinary working memory are additional.
- Checkpoints are read one at a time per chain. Exact R-hat and ESS use a single scalar trace across the saved iterations per diagnostic worker. Full posterior states remain on disk. Diagnostics use temporary binary files and save verified summaries by group.
- Traverse 200 retained positions per chain per forecast batch. Each chain contributes its 20 selected predictions. The integrated scorer reads one such batch at a time, shares it across threads, and accumulates probabilities and group totals. Only scalar summaries, identifiers and aggregate forecasts span batches.
- For the 552-site panel, allow **about 110 GB free on a single Mac** or about 70 GB per host when split. Each model has about 34.7 GB of raw posterior values before compression, up to 20.7 GB of temporary diagnostic traces and about 4.3 GB of forecast files. A portable collection adds another copy of those forecast files. Extra space is needed for the optional second panel. Full production time and peak resident memory have not been measured.

## MCMC and forecasting

Sweeps, warmup, saved draws and forecast selections are per chain. Each full model uses 230,000 sweeps, retains **200,000 posterior draws** without thinning and selects **20,000 forecasts** in total. All retained draws enter diagnostics. Within each chain positions 5, 15, …, 19,995 are selected only for forecasting. Synchronized draw indices are preserved across sites, origins and partitions.

| Profile | Sites | Chains | Sweeps | Warmup | Thin | Saved | Forecast | Fit seed | Forecast seed | Checkpoint |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| smoke | 12 | 4 | 32 | 16 | 2 | 8 | 8 | 980000 | 1000000 | 8 |
| pilot | 192 | 4 | 3,200 | 1,600 | 2 | 800 | 100 | 984000 | 1004000 | 100 |
| full | 552 | 10 | 23,000 | 3,000 | 1 | 20,000 | 2,000 | 985000 | 1005000 | 100 |

The 552-site chain seeds in order are 985011, 985013, 985012, 985014, 985015, 985017, 985016, 985018, 985019 and 985021. The neural seeds are 20260911, 20260912 and 20260913. Each matched model uses the Poisson likelihood, expanded sampler, graph weighting, adaptive prior, projected scale `log(2)/qnorm(.975)` and equal initial grid weights at 0.90, 0.95, 0.98 and 0.995. The optional `innovation_reference` remains unset for Chicago. Only RE-GLS adds mean-preserving network random effects with zero temporal persistence. Check maximum R-hat of 1.01, minimum bulk ESS of 400 and tail ESS of 200, and examine discrete diagnostics and predictive warnings before interpretation.

## Requirements and verification

Use R 4.1 or newer with make and a working C++17 toolchain. Preinstall posterior, BayesLogit, digest, filelock, curl, data.table, ggplot2, jsonlite, magrittr, Rcpp and matrixStats in an R library visible to Rscript. The launcher installs bdynets locally into the output directory. NumPy and PyTorch are required for the neural jobs. Set `BDYNETS_PYTHON` to the desired Python executable if `python3` is unsuitable. See [requirements](neural/requirements.txt), [neural methods](neural/README.md) and [count benchmarks](count/README.md). The package link in the Git checkout points to the repository's bdynets directory. Keep the repository structure intact. The standalone ZIP contains a copy of the same package.

```sh
Rscript --vanilla verify.R
Rscript --vanilla verify-stream.R
Rscript --vanilla run-mac.R --profile=smoke --action=run
```

The first command checks data hashes, panel alignment, all plans and forecast indices without fitting. The second tests ten chains on small data. The third checks the full workflow with 12 sites and smoke settings in its own subdirectory. No production model is required. Smoke results always carry warnings. The two entry points have been tested on macOS. Native Linux and the full 552-site workloads remain untested.

## Two workstations

Alternatively, run the Mac mini and Linux partitions on separate hosts. The Mac mini fits GLS, the historical mean, persistence, selected PNAR and four fixed PNAR variants, ridge, lasso, own-lag and baseline pool. Linux fits RE-GLS, MLP, STGCN and Graph WaveNet. Both launchers are R scripts and work locally without remote submission. Either partition can run on a Mac.

On the Mac mini run

```sh
Rscript --vanilla mac-mini.R --profile=full --action=run --cores=10
Rscript --vanilla mac-mini.R --profile=full --action=collect
```

On Linux run

```sh
Rscript --vanilla linux.R --profile=full --action=run --cores=10
Rscript --vanilla linux.R --profile=full --action=collect
```

See [REPORTING.md](REPORTING.md) to merge the two portable copies and run the integrated score report. Keep the original chain stores in place. The optional `--panels=reference,large` adds the 192-site panel at full settings with reference seeds. Supply identical panel flags to both machines and the report.


## Interpretation

This is a spatial scale evaluation of 2017. It reuses the year and 192 groups of the earlier temporal confirmation. The larger network contains 552 contiguous 2010 census block groups from the same geography, with 1,339 undirected edges. Entry order uses a breadth-first search from the Wrigley Field anchor, positive shared boundary length and GEOID tie breaks, independent of burglary counts. This is a reconstruction from the [pinned public snapshot](https://github.com/chicagocrimedata/datastore/tree/aaf7939321267451d76f7cf9dc660d053ad23c33), with its historical revisions and exclusions of missing or unmapped coordinates. It need not match a different published 552-area data set.

All methods share 2011 prehistory, a 2012–2015 fit, 2016 online history and 12 rolling one-month forecasts in 2017. All 6,624 site-months enter the full comparison. Trend is held at its final training value. Annual seasonality, lagged counts at offsets 1 and 2 and trailing 12-month history remain available at each origin. Restricted benchmarks use their named subset. Hyperparameters use training observations only. Compare predictive means by RMSE, medians by MAE, and full predictive distributions only where available. See [manifest](data/manifest.csv) and [report guide](REPORTING.md).
