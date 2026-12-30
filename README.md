# bdynets

`bdynets` is an R package for Bayesian network analysis. Use GLS to forecast counts from past observations across a network, graphMODE to group time series observed on a graph, or LPR to estimate latent node positions from pairwise counts.

[Install](#install) · [Run a GLSS example](#select-lagged-relationships-with-glss) · [Examples](examples/) · [Public sources](dataset-index/)

## Where to start

| Goal | Open |
| --- | --- |
| Install or develop the R package | [bdynets](bdynets/) |
| Try a demo or inspect a map | [Examples by input requirement](examples/) · [Saved maps and data](data/) · [Offline OSM graphs](data/demo/#offline-osm-graphs) |
| Reproduce a study | [GLS](GLS-paper/) · [graphMoDE](graphMoDE/) · [GP-LPR](GP-LPR/) |
| Find the original provider | [Public dataset index](dataset-index/) |

The package demo below generates its own data. The compact inputs accompany the papers for replication. [Mapping examples](data/raw/) use separately obtained source records. For a small real-data example, try the [100-station Divvy panel](graphMoDE/applications/divvy/input/).

<a id="install"></a>

## Install from GitHub

To reproduce the GLS paper, start with the [paper setup](GLS-paper/README.md#install-from-github). It builds the package and installs the analysis dependencies in one step. For interactive use, follow the package installation below.

Source installation requires R 4.1 or later and compilers for C and C++17.
Run the following in R to install from GitHub. If you already have a checkout,
use `pak::pak("./bdynets")` from the repository root in place of the GitHub command.

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("sj156/bdynets/bdynets")
library(bdynets)
```

## Fit adaptive GLS

Use [`gls_fit_adaptive()`](bdynets/GLS.md#adaptive-gls) to separate lagged associations from a common shock and graph-correlated deviations. The model estimates distinct own- and cross-lag scales and a rank-one change in lag coefficients. [Short Poisson pilots](GLS-paper/README.md#adaptive-gls-pilots) cover Studies 1, 3 and 4. The common-reversal forecasts became more stable across seeds, but the latent components still mix poorly.

The earlier specification is **Pooled GLS**, a simplified working model. To reproduce those fits, keep `gls_fit_general()` with `gls_control(baseline_pooling = "adaptive")`. Its historical option and saved labels retain their meaning.

## Select lagged relationships with GLSS

GLSS is part of `bdynets`. This short example fits GLS to eight simulated road links, selects lagged relationships on a validation window, and forecasts held-out counts.

```r
demo <- gls_run_multihop_example("smoke", side = 2L)
sum(demo$dss$d > 0)  # Number of retained lagged relationships
demo$scores[, c("Model", "MAECount", "Coverage95")]
```

## Reproduce the GLS experiments and applications

The [GLS replication guide](GLS-paper/README.md) covers setup, study runs and reports. The three historical applications compare GLS, Pooled GLS and GLSS. Each task fits two models and derives GLSS from the vanilla GLS draws.

| Application | Forecast task | Driver |
| --- | --- | --- |
| [Chicago Divvy](GLS-paper/applications/divvy/study/README.md) | Smooth a year of counts on 24 bicycle routes and forecast three and 24 hours ahead | [divvy-study.R](GLS-paper/tools/divvy-study.R) |
| [Chicago burglaries, 2017](GLS-paper/applications/chicago-workstations/README.md) | Compare GLS, RE-GLS and competitors in 552 census block groups | [run-mac.R](GLS-paper/applications/chicago-workstations/run-mac.R) |
| [Chicago burglaries, 2015](GLS-paper/applications/chicago-crime/study/README.md) | Reproduce the earlier 552-group comparison | [chicago-study.R](GLS-paper/tools/chicago-study.R) |
| [Bay Area PeMS](GLS-paper/applications/pems/bay-area/README.md) | Forecast 15-minute traffic counts at 225 monitored road groups | [Verify data](GLS-paper/applications/pems/bay-area/verify.R) |
| [Orange County PeMS](GLS-paper/applications/pems/study/README.md) | Forecast 15-minute traffic counts at 12 pilot detectors or across the full 184-detector network | [pems-study.R](GLS-paper/tools/pems-study.R) |

For simulations, see [Study 1 · Graph error](GLS-paper/study1-README.md), [Study 2 · Directed grid](GLS-paper/study2-README.md), [Study 3 · Upstream surges](GLS-paper/study3-README.md) and [Study 4 · Sign reversal](GLS-paper/study4-README.md). The [one-day walkthroughs](GLS-paper/README.md#cases-for-collaborator-review) use smaller example datasets.

## graphMODE

graphMODE uses the graph to inform which series share a trajectory. In this
Gaussian example, sites A, B, and C form a path. The first two series fall
after the second observation while the third rises. The final matrix shows the
fraction of retained draws in which each pair shares a group.

```r
Y <- rbind(A = c(1.0, 0.8, -1.0, -0.8),
           B = c(0.9, 1.1, -0.9, -1.1),
           C = c(-1.0, -0.8, 1.0, 0.8))
W <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))
graph <- gmde_graph(W, rownames(Y))
design <- cbind(intercept = 1, contrast = c(1, 1, -1, -1))
expert <- gmde_expert("gaussian", design, prior = list(
  m0 = c(0, 0), C0 = diag(c(25, 25)), variance = list(shape = 2, scale = 1)
))
fit <- gmde_fit(Y, graph, K = 2, expert = expert, mcmc = gmde_mcmc(seed = 1))
gmde_partition(fit)$psm
```

- **Paper simulation.** The dynamic Poisson study compares eight methods on two synthetic road networks using group recovery and 48-step forecasts. [Study scripts, results, and chain diagnostics](graphMoDE/README.md)
- **Paper application.** TODO — link the real-data application when available.

## LPR

The Poisson latent-position model relates the expected count on a pair of
nodes to their endpoint effects, the inner product of their positions, and
exposure. This demo simulates counts for eight nodes at two exposure levels.
For each level, it aligns the estimated positions with the generating
positions and reports the root mean squared coordinate error.

```r
study <- lpr_run_study(tempfile(fileext = ".rds"), profile = "quick")
sapply(study$cases, function(x) lpr_recovery(x$fits, x$truth)$position_rmse)
```

- **Paper simulation.** The manuscript figure compares position recovery at exposures 1 and 10. The study guide explains how to run the R pilot and how to regenerate the figure from the archived draws. [Study guide](GP-LPR/README.md) · [Manuscript figure](GP-LPR/reports/aligned_positions.pdf)
- **Paper application.** TODO — link the planned PeMS freeway accident analysis when available.

## Find data for an analysis

The [dataset index](dataset-index/README.md) links to external providers. Start with [road traffic](dataset-index/README.md#transportationroad-traffic) for detector counts or [bike share](dataset-index/README.md#transportationbike-share) for trip records.

For the paper applications, follow the study guides above to match the published preprocessing and forecast windows. The [data guide](data/) distinguishes prepared study inputs from saved visualizations.

## Demo data and removal requests

See [source attribution and terms](data/RIGHTS.md) and [local input setup](data/raw/). The [demo guide](data/demo/) lists prepared study panels and map inputs. Third-party datasets remain subject to their providers’ terms. Check those terms before reusing or redistributing the data.

If you believe a demo file may infringe copyright, [contact the package maintainer](mailto:jiangsheng@cuhk.edu.cn) with the file path and a description of the concern. We will promptly remove the affected data from the repository while we review the request. Where possible, we will replace the file with a link to the provider or instructions for obtaining it.

## Data preparation, numerical kernels and package development

- Prepare traffic flow, speed and origin–destination maps, or draw network topology and time series. [Examples](examples/) · [Prepared inputs and plotting](bdynets/inst/INPUT-FORMAT.md)
- Reuse the scalar Gaussian state-space sampler and Poisson filtering kernels from R or C++. [Numerical kernel guide](bdynets/CPP-KERNELS.md)
- Build the package, run its tests, and locate historical samplers. [Package guide](bdynets/README.md) · [Migration record](MIGRATION.md)
