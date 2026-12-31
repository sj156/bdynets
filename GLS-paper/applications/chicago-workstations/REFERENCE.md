# Chicago study reference

[Run the comparison](README.md) · [Read the report](REPORTING.md) · [Panel manifest](data/manifest.csv)

## Install dependencies

Run these commands from `chicago-workstations` if you need a new environment. The launcher uses the package linked from the repository or bundled in the standalone ZIP. Keep the folder structure intact.

```sh
Rscript --vanilla -e 'install.packages(c("posterior", "BayesLogit", "digest",
  "filelock", "curl", "data.table", "ggplot2", "jsonlite", "magrittr", "Rcpp",
  "matrixStats", "processx"), repos = "https://cloud.r-project.org")'

python3 -m venv "$HOME/.venvs/bdynets-chicago"
export BDYNETS_PYTHON="$HOME/.venvs/bdynets-chicago/bin/python"
"$BDYNETS_PYTHON" -m pip install -r neural/requirements.txt
```

Repeat the `export` command in each new terminal. If you already have [NumPy and PyTorch](neural/requirements.txt), point `BDYNETS_PYTHON` at that interpreter or use the default `python3`. The neural jobs need Python. Only the concurrent queue option needs `processx`.

## Data and comparison

The 552 contiguous 2010 census block groups have 1,339 undirected edges. Groups enter the panel in breadth-first order from Wrigley Field, with positive shared boundary length and GEOID tie breaks. Selection is independent of burglary counts. The [pinned public snapshot](https://github.com/chicagocrimedata/datastore/tree/aaf7939321267451d76f7cf9dc660d053ad23c33) includes historical revisions and excludes missing or unmapped coordinates. This spatial comparison reuses the year and 192 sites of the earlier temporal study.

All methods use 2011 prehistory, 2012–2015 fitting data, 2016 online history and 12 rolling one-month forecasts in 2017. Evaluation includes all 6,624 site-months. The trend stays fixed at its final training value. Annual seasonality, counts at lags 1 and 2, and trailing 12-month history are available at each origin. Restricted benchmarks use their designated subsets. Hyperparameters use training observations only.

For the optional 192-site panel alongside the full panel, use `--panels=reference,large` for both individual host scripts, their collection commands and the report. Allow additional disk space.

## Sampling and prediction

Sweeps, warmup, saved draws, forecast selections and checkpoint intervals are per chain.

| Profile | Sites | Chains | Sweeps | Warmup | Thin | Saved | Forecast | Fit seed | Forecast seed | Checkpoint |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| smoke | 12 | 4 | 32 | 16 | 2 | 8 | 8 | 980000 | 1000000 | 8 |
| full | 552 | 8 | 23,000 | 3,000 | 1 | 20,000 | 2,000 | 985000 | 1005000 | 100 |

Each Bayesian model retains 160,000 draws for diagnostics. Positions 5, 15, …, 19,995 per chain give 16,000 forecast draws per model. The same draw IDs apply across sites, origins and partitions. The full chain seeds are 985011, 985013, 985012, 985014, 985015, 985017, 985016 and 985018. Neural seeds are 20260911, 20260912 and 20260913.

Both models use the Poisson likelihood, expanded sampler, graph weighting, adaptive prior, projected scale `log(2)/qnorm(.975)` and equal initial weights at discounts 0.90, 0.95, 0.98 and 0.995. Chicago leaves `innovation_reference` unset. RE-GLS adds mean-preserving network random effects with zero temporal persistence.

Review R-hat above 1.01, bulk ESS below 400, tail ESS below 200, discount diagnostics and predictive warnings. The report retains warnings and omits failed fits from rankings. If a site-specific Poisson fit overflows, the remaining methods still use all 552 sites. An incomplete report returns a nonzero exit code.

## Resources and restarts

`run-mac.R` runs the two host batches in sequence by default. On a machine with at least 10 available physical cores, add `--competitor-cores=2` to the plan, check and run commands to run two benchmark queues alongside the eight chains. Each queue writes a separate log. The launcher checks the combined worker count against detected physical cores and scheduler limits.

| Queue | Workers | Jobs | Order |
|---|---:|---:|---|
| Bayesian | 8 | 2 | GLS, then RE-GLS |
| Other competitors | 1 | 17 | Two references, nine count models, MLP and STGCN |
| Graph WaveNet | 1 | 3 | One fit per seed |

Each chain uses one numerical thread. Fitting, diagnostics and forecasting run in sequence within a model. The scorer uses up to eight workers after fitting. Per model, allow about 27.8 GB of raw posterior values, up to 16.6 GB of diagnostic scratch and about 3.4 GB of forecast files. Collection copies forecasts again. Full run time and peak resident memory have yet to be measured.

- The sampler writes 100-sweep blocks using zstd when available and gzip otherwise. At each write, the individual states and their packed copy hold at most 200 retained records per chain, in addition to ordinary working memory.
- Each diagnostic worker reads up to 32 adjacent traces at a time. Forecast batches cover 200 retained positions per chain and use 20 predictions per chain. The scorer processes one batch at a time.
- A compatible fit can be reused after downstream code changes. Affected outputs go into `history/`. Changes confined to count or neural engines leave Bayesian signatures intact. The saved result includes `result$metadata$wall_seconds` and `result$metadata$chain_seconds`.

To resume an older run, use its original code and absolute output path. Commit `f7b59c8` contains the ten-chain .9023 launcher. Use `3cbba1a` for .9017. Keep these results separate from the eight-chain runs.

## Software checks

Run these optional checks from `chicago-workstations`. The short fits test the software and can produce convergence warnings.

| Command | What it checks |
| --- | --- |
| `Rscript --vanilla verify.R` | Data and forecast indices without fitting |
| `Rscript --vanilla verify-stream.R` | Eight short chains, forecasts and restarts |
| `Rscript --vanilla verify-report.R` | Synthetic forecast scores on the full draw schedule |
| `Rscript --vanilla run-mac.R --profile=smoke --action=run` | All 16 test jobs on 12 sites with four short chains per Bayesian model |

To test concurrent benchmarks on six workers, add `--competitor-cores=2` to the last command.
