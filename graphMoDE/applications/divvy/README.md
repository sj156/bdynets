# Do nearby Divvy stations share hourly departure patterns?

This application compares Exp-W graphMoDE with graph-free MoDE on the same 100 Chicago stations. Both models use the [V5-E-A count model](../../studies/urban-v5ea-20261223/graphMoDE-v5ea.tex). The two launchers change only the allocation model. The pilot gave mixed forecast rankings, and the four chains of each method did not converge. The results are exploratory.

The [compact panel](input/panel.rds) contains 100 rows of hourly departure counts, the May station attributes and the fixed geographic graph. The file is 120,858 bytes. [Data definitions and provenance](input/README.md) describe the source files, missing station IDs and possible service gaps. No raw trip downloads are needed to fit the models.

## Run from this directory

Use R 4.1 or newer with a C++ compiler configured for Rcpp. The original run used R 4.6.0, Rcpp 1.1.1-1.1 and posterior 1.7.0. The comparison requires digest, Rcpp and posterior. The optional HTML report needs rmarkdown, knitr, ggplot2, ragg and Pandoc. Rebuilding the panel from monthly CSVs also requires data.table.

```r
install.packages(c("digest","Rcpp","posterior","rmarkdown","knitr","ggplot2","ragg"))
```

Run the data checks and reproduce the descriptive figure without fitting either model.

```sh
Rscript --vanilla input/verify.R
Rscript --vanilla tools/divvy-figure.R
```

The figure and the numbers behind it are saved in `results/figures/`. To preview the chain plans, run each launcher with `--action=plan` or omit the action. The following smoke commands fit 12 sweeps per chain into `tests/` and check the matched starts, training likelihoods and first forecast. They do not estimate the pilot scores.

```sh
Rscript --vanilla tools/divvy-mode.R --action=run --profile=smoke
Rscript --vanilla tools/divvy-competitors.R --action=run --profile=smoke
Rscript --vanilla tools/divvy-compare.R --action=run --profile=smoke
```

For the **pilot**, run one launcher for each model, then score both fits together. The last command reads saved results and renders `results/Divvy.html`. It never starts a fit.

```sh
Rscript --vanilla tools/divvy-mode.R --action=run --cores=4
Rscript --vanilla tools/divvy-competitors.R --action=run --cores=4
Rscript --vanilla tools/divvy-compare.R --action=run --cores=8
Rscript --vanilla tools/divvy-compare.R --action=report
```

The first launcher runs graphMoDE and the second runs MoDE. The comparison launcher reads all eight completed chains. The launchers also accept paths from other working directories. To keep outputs elsewhere, supply the same `--output=path` to every launcher for a profile. Relative output paths resolve from the calling directory. Keep separate directories for smoke and pilot runs. Use `--cores=1` on Windows.

The two fits each run four chains with 2,000 warmup and 2,000 retained sweeps. Each chain saves an atomic checkpoint every 250 sweeps by default. Set `--chunk=100` on either fitting command to change that interval. Run the same command after interruption to resume a matching checkpoint. Completed chains are reused only under matching code, data, budget and runtime metadata. Avoid launching the same chain twice in the same directory. A verified final file replaces the need for that chain's checkpoint.

## Study design and interpretation

Select the 100 stations with most recorded starts in May 2026, and join two stations if either is among the other's five nearest. The graph has 309 edges, weighted using estimated distance decay. The two models share the 24 hours of May 31 as lag history. The 168 training hours of June 1–7 contain 58,429 departures. Evaluation uses 16,800 station-hours on June 8–14, with 54,199 departures. The exploratory screen examined aggregate weekday profiles for June.

The graph model learns both bandwidth and range in the Matérn softmax gate. MoDE uses a shared Dirichlet vector with concentration 0.1 per component, following the [paired MoDE specification](../../studies/urban-v5d-20261220/graphMoDE-v5d.tex). Each of ten experts corresponds to one lag order. Group members share a Poisson rate with a dynamic intercept, lagged group means on the log-one-plus scale, three daily harmonics and a group-hour Gaussian shock of variance 0.01. Volume and timing can both affect membership.

The study archive supplied model equations and settings. This implementation uses different MCMC transitions from the synthetic study. It integrates the persistent Gaussian states and seasonal coefficients conditional on the log rates. Site moves recompute lag designs and discount recursions for both affected groups. Order moves carry whole groups with their log rates, discounts and gate columns. The intensity update combines an elliptical slice step with the exact likelihood correction and a conditional rejection step. The graph block uses whitened Metropolis and elliptical slice updates.

The two methods start each paired chain from the same k-means partition of square-rooted training counts, initial rates and discounts. Initialization seeds are 261209901–904, and sampling seeds are 261211901–904. All fit diagnostics use the retained sweeps except fitted rates and forecasts, which use 200 evenly spaced log-rate snapshots per chain. Floating-point and library differences can affect the MCMC paths.

The next-hour forecast uses only past counts. Each training draw retains its group assignments and discounts while the state distribution updates sequentially by Gaussian moment matching after observing each group total. Equal weights combine all training draws and chains. The resulting forecasts are approximate ensembles. We also report predictive medians and intervals after observing extreme mean forecasts. Omission checks change scoring only. The full comparison retains all observations and chains.

## Outputs and independent checks

- `results/partitions/` contains station memberships, Dahl representatives, coassignment frequencies and adjusted Rand indices. Group numbers are local to each partition. The peer comparison uses other stations' observed counts at the same hour and is retrospective.
- `results/diagnostics/` contains rank-normalized split R-hat, bulk and tail effective sample sizes, and proposal counts. The criteria are R-hat below 1.01 and both effective sizes at least 400. Constant or undefined summaries remain unresolved.
- `results/prediction/` contains daily and chain-level scores, station-hour forecasts, count quantiles, likelihood checks, quadrature comparisons and exclusion analyses. Chain 0 denotes the equal-chain summary.
- The comparison checks the model and panel hashes, all 1,600 training likelihood snapshots, and the forecast scores against saved outputs. To run the additional checks below with a custom results directory, set the `DIVVY_OUTPUT` environment variable to its absolute path. The final three checks require completed pilot chains.

```sh
Rscript --vanilla check-gate.R
Rscript --vanilla check-kernel.R
Rscript --vanilla partition.R
Rscript --vanilla check-restart.R
Rscript --vanilla check-prediction.R
Rscript --vanilla check-spike.R
```

## Attribution

The City of Chicago owns the [Divvy data](https://divvybikes.com/system-data). This noncommercial study includes derived station counts and geographic summaries as source material under the [Divvy Data License Agreement](https://divvybikes.com/data-license-agreement). The [MIT code licence](../../LICENSE-CODE.md) excludes the data. The shared trigamma header retains its [original notice](include/LICENSE).

[Replication inputs and provider terms](../../../data/RIGHTS.md)
