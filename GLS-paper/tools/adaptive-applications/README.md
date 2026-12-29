# Adaptive GLS application pilots

Run the four-chain negative-binomial adaptive GLS pilot on macOS or Linux. The launcher reads the checked-in application archives, reconstructs the six panels and verifies every raw lag matrix against the pilot checksums in `inputs.R`. The `revision` field in each input identifies the archive snapshot. The run manifest records the installed sampler separately.

## Install from this checkout

Start in the repository root, the directory containing both `bdynets/` and `GLS-paper/`. Use R 4.1 or later, a C++17 compiler and the dependencies listed in `bdynets/DESCRIPTION`. These shell commands install missing R dependencies from CRAN and build this checkout into a separate library.

```sh
pilot="$PWD/GLS-paper/tools/adaptive-applications/run.R"
out="$HOME/adaptive-gls-pilot"
lib="$out/library"
mkdir -p "$lib"
export R_LIBS="$lib${R_LIBS:+:$R_LIBS}"
Rscript --vanilla -e '
  deps <- c("posterior","BayesLogit","digest","filelock","curl","data.table",
            "ggplot2","jsonlite","magrittr","Rcpp")
  missing <- setdiff(deps, rownames(installed.packages()))
  if (length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
'
R CMD INSTALL --preclean --clean --library="$lib" bdynets
```

With the package installed, the pilot runs offline. The script finds `GLS-paper/applications/` relative to its own path. You can invoke the absolute script path from any directory. Keep the output directory and package library at stable locations for checkpoint recovery. If you open a fresh shell, set `pilot`, `out`, `lib` and `R_LIBS` again.

## Run and resume

```sh
export WORKERS=4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$pilot" all prepare "$out"
Rscript --vanilla "$pilot" all smoke "$out"
Rscript --vanilla "$pilot" small joint "$out"
Rscript --vanilla "$pilot" all joint "$out"
Rscript --vanilla "$pilot" all long "$out"
```

Choose one panel key from the table or `all` for sequential runs. Each mode prepares its own inputs if needed. `WORKERS` caps concurrent chains and defaults to four. Set it to one for serial execution. Separate machines can run individual panels with separate local output directories.

| Mode | Sweeps per chain | Warm-up | Thin | Retained draws across four chains |
|---|---:|---:|---:|---:|
| `prepare` | — | — | — | 0 |
| `smoke` | 8 | 4 | 1 | 16 |
| `joint` | 400 | 200 | 2 | 400 |
| `long` | 1,600 | 800 | 8 | 400 |

The smoke test exercises every test date and checks forecast finiteness. Its draws are too few for inference. Both pilot budgets use the joint regression updates with `expanded = TRUE` and a forecast seed equal to the fit seed plus 20,000. `long` restarts at the same seed with a new warm-up and thinning schedule. It is a sensitivity check on run length. Check diagnostics before interpreting the results.

| Panel | Series | Lags | Training rows | Test rows | Scored cells | Seed |
|---|---:|---|---:|---:|---:|---:|
| `divvy` | 24 | 1, 2, 3, 4, 8, 56 | 360 | 168 | 4,032 | 721000 |
| `winter` | 24 | 1, 2, 3, 4, 8, 56 | 360 | 160 | 3,840 | 722000 |
| `pems` | 12 | 1, 480 | 768 | 288 | 3,455 | 723000 |
| `small` | 20 | 1, 2 | 36 | 12 | 240 | 726000 |
| `south` | 36 | 1, 2 | 36 | 12 | 432 | 725000 |
| `chicago` | 144 | 1, 2 | 36 | 12 | 1,728 | 724000 |

Each receiver includes its own and adjacent series at every specified lag. Forecasts are rolling one-step predictions. Intervening observations after training update the latent states before scoring.

- Divvy scores weekdays in August 2026 and February 2026 after training on the preceding two months of weekdays. Delays use the complete three-hour calendar, including weekend observations. Controls are time slot and weekday.
- PeMS scores June 16–18, 2026 on a 96-slot workday clock. Receiver history is the centered log of one plus the mean count at the same slot over the preceding five workdays. The supplied quality mask excludes one test cell.
- Chicago uses the first 20, 36 or 144 areas in the archived panel ordering. Training covers 2011–2013, 2014 updates the filter and 2015 is scored. History uses the previous 12 months, with the same transformation as PeMS.

## Files

The launcher writes `inputs/PANEL.rds` and `results/PANEL-MODE/` below the output directory. Repeat the same command after interruption to resume at the last committed checkpoint (every 100 sweeps and the final sweep). Completed runs are skipped after manifest validation. Use a fresh output directory when changing the installed package, inputs or R version. Compilers, R versions and numerical libraries can affect exact draws across machines.

- `scores.csv` reports cell-level MAE, RMSE, negative log predictive density, and 95% count interval coverage and mean width. Errors use the integrated predictive means.
- `diagnostics.csv` reports parameter summaries, R-hat and effective sample sizes.
- `prediction.rds` contains the combined prediction, per-chain means, diagnostics, seeds and timings.
- `manifest.rds`, `fit.rds` and `chains/` preserve run settings and disk-backed posterior draws. The fit references its local chain directory. Keep these together at their original location for further posterior queries.
