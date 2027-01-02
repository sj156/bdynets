# bdynets

`bdynets` is an R package for forecasting network counts with GLS, clustering time series with graphMoDE and estimating latent node positions with LPR.

**Reproducing the GLS studies?** Start with the [application launcher guides](GLS-paper/applications/README.md). It includes Divvy, PeMS and Chicago. The example below is a short software check for package users.

<a id="install"></a>
<a id="install-from-github"></a>

## Step 1. Install the R package

Use R 4.1 or later with C and C++17 build tools. Run this in R.

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("sj156/bdynets/bdynets")
library(bdynets)
```

With a local checkout, use `pak::pak("./bdynets")` from the repository root in place of the GitHub installation line.

<a id="select-lagged-relationships-with-glss"></a>

## Step 2. Run a small GLS example

This example simulates counts on eight road links. The `selection = "dss"` option also fits GLSS, which selects lagged relationships using validation data.

```r
cfg <- gls_control("smoke", selection = "dss")
demo <- gls_run_multihop_example("smoke", side = 2L, control = cfg)
```

## Step 3. Inspect the forecasts

```r
sum(demo$dss$d > 0)
demo$scores[, c("Model", "MAECount", "Coverage95")]
```

Expect a count of selected relationships and two score rows, GLS and GLSS. The columns show mean absolute error and empirical coverage of 95% prediction intervals. The short chains are for checking the installation only.

<a id="fit-adaptive-gls"></a>
<a id="reproduce-the-gls-experiments-and-applications"></a>

## Choose your next task

| Goal | Start here |
| --- | --- |
| Fit Adaptive GLS to a count panel | [Worked R example](bdynets/README.md) · [Model and data requirements](bdynets/GLS.md#adaptive-gls) |
| Run the two-discount studies | [Chicago, annual Divvy and PeMS](GLS-paper/applications/two-discounts/README.md) · Eight parallel chains per model |
| Reproduce the earlier eight-chain studies | [Divvy](GLS-paper/applications/four-models/DIVVY.md) · [PeMS](GLS-paper/applications/four-models/PEMS.md) · [Chicago negative binomial](GLS-paper/applications/four-models/CHICAGO-NB.md) · [Chicago Poisson](GLS-paper/applications/chicago-workstations/README.md) |
| Reproduce simulations or earlier applications | [GLS replication guide](GLS-paper/README.md) |
| Cluster time series or estimate node positions | [graphMoDE](graphMoDE/README.md) · [GP-LPR](GP-LPR/README.md) |
| Find data or draw maps | [Examples](examples/) · [Prepared inputs](data/) · [Offline OSM graphs](data/demo/#offline-osm-graphs) · [Public sources](https://github.com/sj156/transAI/blob/main/dataset-index/README.md) |

<details>
<summary>Gaussian graphMoDE example</summary>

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

</details>

<details>
<summary>Latent position example</summary>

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

</details>

## Find data for an analysis

The [transAI dataset index](https://github.com/sj156/transAI/blob/main/dataset-index/README.md) links to external providers. Start with [road traffic](https://github.com/sj156/transAI/blob/main/dataset-index/README.md#transportationroad-traffic) for detector counts or [bike share](https://github.com/sj156/transAI/blob/main/dataset-index/README.md#transportationbike-share) for trip records.

For the paper applications, follow the study guides above to match the published preprocessing and forecast windows. The [data guide](data/) distinguishes prepared study inputs from saved visualizations.

## Demo data and removal requests

See [source attribution and terms](data/RIGHTS.md) and [local input setup](data/raw/). The [demo guide](data/demo/) lists prepared study panels and map inputs. Third-party datasets remain subject to their providers’ terms. Check those terms before reusing or redistributing the data.

If you believe a demo file may infringe copyright, [contact the package maintainer](mailto:jiangsheng@cuhk.edu.cn) with the file path and a description of the concern. We will promptly remove the affected data from the repository while we review the request. Where possible, we will replace the file with a link to the provider or instructions for obtaining it.

## Data preparation, numerical kernels and package development

- Prepare traffic flow, speed and origin–destination maps, or draw network topology and time series. [Examples](examples/) · [Prepared inputs and plotting](bdynets/inst/INPUT-FORMAT.md)
- Reuse the scalar Gaussian state-space sampler and Poisson filtering kernels from R or C++. [Numerical kernel guide](bdynets/CPP-KERNELS.md)
- Build the package, run its tests, and locate historical samplers. [Package guide](bdynets/README.md) · [Migration record](MIGRATION.md)
