# Chicago burglary forecasts on a Mac or two workstations

## Formal comparison on one Mac

The full study compares monthly 2017 burglary forecasts across 552 census block groups. Start in a checkout with **bdynets 0.3.0.9023**. The following commands preview the 22 jobs and check the dependencies for a 12-core Mac. Neither starts a fit.

```sh
cd GLS-paper/applications/chicago-workstations
Rscript --vanilla run-mac.R --action=plan --cores=10 --competitor-cores=2
Rscript --vanilla run-mac.R --action=check --cores=10 --competitor-cores=2
```

To start or resume, use the same output directory and source revision. Choose a disk with about 110 GB free.

```sh
Rscript --vanilla run-mac.R --action=run --profile=full --cores=10 --competitor-cores=2
```

Existing .9017 checkpoints need the original package and launchers. Both are available at commit `3cbba1a`. Keep the original absolute output directory when resuming. The .9023 launchers validate their own source and data signatures. For a compatible fit, a change to a downstream diagnostics, prediction or scoring file archives the affected outputs under `history/`. Independent count and neural engine changes do not affect a Bayesian fit. Read `result$metadata$wall_seconds` for phase timing and `result$metadata$chain_seconds` for initialization and sampling seconds.

The output directory defaults to `~/bdynets-chicago-9023/one-mac`. Use `--output=/absolute/path` to choose another disk. The three queues run concurrently. Each queue runs its own methods in order.

| Queue | Maximum workers | Jobs | Order |
|---|---:|---:|---|
| GLS | 10 | 2 | GLS followed by RE-GLS |
| Count and neural competitors | 1 | 17 | Two reference forecasts, nine count models, MLP and STGCN |
| Graph WaveNet | 1 | 3 | One fit for each seed |

Use `--competitor-cores=0` or omit that flag to run the original two batches sequentially with up to ten workers in total. The split schedule requires the R package `processx`. The CPU check counts the chain workers and both competitors against the physical core count and scheduler allocation. Both schedules use the same model settings and verified checkpoints. The split schedule writes separate logs for each batch.

The launcher waits for all queues, then scores the available results. Open the printed `large/index.html` path. If a fit fails, its row in `jobs.csv` records the reason, the report is marked incomplete and the command exits with a nonzero status. Site-specific Poisson regressions can overflow on sparse series. The report excludes a failed model from rankings and keeps all 552 sites for the other models. Review warnings for extreme finite forecasts before comparing methods.

Use `Rscript --vanilla run-mac.R --action=report --cores=10` with the same output directory to rebuild the report without fitting.

## Memory, storage and cores

Each Bayesian model uses ten simultaneous chains. Each worker uses one numerical library thread. Sampling, diagnostics and forecasting run in sequence within a model. The integrated scorer uses at most ten workers after fitting finishes. Each neural job uses one CPU thread.

- Save each chain in 100-iteration blocks. At a flush, the individual records and their packed copy together account for at most 200 retained iteration records per chain. Both are released after the write. Current sampler state, model matrices, the R runtime and ordinary working memory are additional.
- Checkpoints are read one at a time per chain. Workers read up to 32 adjacent traces at a time for exact rank diagnostics. Bulk ESS and R-hat reuse the same bulk ranks. New posterior chunks use zstd when R supports it and gzip otherwise. Full posterior states remain on disk. Diagnostics use temporary binary files and save verified summaries by group.
- Traverse 200 retained positions per chain per forecast batch. Each chain contributes its 20 selected predictions. The integrated scorer reads one such batch at a time, shares it across threads, and accumulates probabilities and group totals. Only scalar summaries, identifiers and aggregate forecasts span batches.
- For the 552-site panel, allow **about 110 GB free on a single Mac** or about 70 GB per host when split. Each model has about 34.7 GB of raw posterior values before compression, up to 20.7 GB of temporary diagnostic traces and about 4.3 GB of forecast files. A portable collection adds another copy of those forecast files. Extra space is needed for the optional second panel. Full production time and peak resident memory have not been measured.

## MCMC and forecasting

Sweeps, warmup, saved draws and forecast selections are per chain. Each full model uses 230,000 sweeps, retains **200,000 posterior draws** without thinning and selects **20,000 forecasts** in total. All retained draws enter diagnostics. Within each chain positions 5, 15, …, 19,995 are selected only for forecasting. Synchronized draw indices are preserved across sites, origins and partitions.

| Profile | Sites | Chains | Sweeps | Warmup | Thin | Saved | Forecast | Fit seed | Forecast seed | Checkpoint |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| smoke | 12 | 4 | 32 | 16 | 2 | 8 | 8 | 980000 | 1000000 | 8 |
| full | 552 | 10 | 23,000 | 3,000 | 1 | 20,000 | 2,000 | 985000 | 1005000 | 100 |

The 552-site chain seeds in order are 985011, 985013, 985012, 985014, 985015, 985017, 985016, 985018, 985019 and 985021. The neural seeds are 20260911, 20260912 and 20260913. Each matched model uses the Poisson likelihood, expanded sampler, graph weighting, adaptive prior, projected scale `log(2)/qnorm(.975)` and equal initial grid weights at 0.90, 0.95, 0.98 and 0.995. The optional `innovation_reference` remains unset for Chicago. Only RE-GLS adds mean-preserving network random effects with zero temporal persistence. Check maximum R-hat of 1.01, minimum bulk ESS of 400 and tail ESS of 200, and examine discrete diagnostics and predictive warnings before interpretation.

## Requirements and verification

Use R 4.1 or newer with make and a working C++17 toolchain. Preinstall posterior, BayesLogit, digest, filelock, curl, data.table, ggplot2, jsonlite, magrittr, Rcpp and matrixStats in an R library visible to Rscript. The launcher installs bdynets locally into the output directory. NumPy and PyTorch are required for the neural jobs. Set `BDYNETS_PYTHON` to the desired Python executable if `python3` is unsuitable. See [requirements](neural/requirements.txt), [neural methods](neural/README.md) and [count benchmarks](count/README.md). The package link in the Git checkout points to the repository's bdynets directory. Keep the repository structure intact. The standalone ZIP contains a copy of the same package.

```sh
Rscript --vanilla verify.R
Rscript --vanilla verify-stream.R
Rscript --vanilla run-mac.R --profile=smoke --action=run --competitor-cores=2
```

The first command checks data hashes, panel alignment, all plans and forecast indices without fitting. The second tests ten chains on small data. The third checks the split workflow with four chain workers and two competitor workers on 12 sites in a separate subdirectory. No production model is required. Smoke results always carry warnings. The smoke checks cover execution on macOS. They cannot establish convergence or validate native Linux execution.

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
