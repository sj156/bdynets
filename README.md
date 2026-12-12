# bdynets

`bdynets` is an R package for Bayesian network analysis. GLS estimates how counts
propagate between links, graphMODE groups series observed on a graph, and LPR
estimates latent node positions from counts observed on pairs of nodes.

<a id="install"></a>

## Install from GitHub

Source installation requires R 4.1 or later and compilers for C and C++17.
Run the following in R to install from GitHub. If you already have a checkout,
use `pak::pak("./bdynets")` from the repository root in place of the GitHub command.

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("sj156/bdynets/bdynets")
library(bdynets)
```

## Select lagged relationships with GLSS

GLSS is part of `bdynets`. This short example fits GLS to eight simulated road links, selects lagged relationships on a validation window, and forecasts held-out counts.

```r
demo <- gls_run_multihop_example("smoke", side = 2L)
sum(demo$dss$d > 0)  # Number of retained lagged relationships
demo$scores[, c("Model", "MAECount", "Coverage95")]
```

## Reproduce the GLS experiments and applications

The [GLSS reproduction guide](GLS-paper/README.md) walks through the paper environment, separate R launchers for GLS and its competitors, and the commands to generate reports.

| Analysis | Data or design |
| --- | --- |
| [Study 1 · Graph error](GLS-paper/study1-README.md) | Correct and displaced links on the same simulated counts |
| [Study 2 · Directed grid](GLS-paper/study2-README.md) | Signal strength, propagation distance and time-varying coefficients |
| [Study 3 · Upstream surges](GLS-paper/study3-README.md) | Paired upstream and downstream surge conditions |
| [Study 4 · Sign reversal](GLS-paper/study4-README.md) | Recovery after a lag coefficient changes sign |
| [Chicago Divvy](GLS-paper/applications/divvy/workstation/README.md) | Annual smoothing on 24 OD routes and summer forecasts at one-step and 24-hour horizons |
| [Chicago burglary](GLS-paper/applications/chicago-crime/README.md) | Full 552-block monthly counts, fixed pilot subsets, exploratory comparisons and EDA |
| [One-day traffic walkthroughs](GLS-paper/README.md#cases-for-collaborator-review) | Bundled Chicago bike departures and California freeway counts |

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

## Traffic data, numerical kernels and package development

- Prepare traffic flow, speed and origin–destination maps, or draw network topology and time series. [Example reports](examples/README.md) · [Prepared inputs and plotting](bdynets/inst/INPUT-FORMAT.md)
- Reuse the scalar Gaussian state-space sampler and Poisson filtering kernels from R or C++. [Numerical kernel guide](bdynets/CPP-KERNELS.md)
- Build the package, run its tests, and locate historical samplers. [Package guide](bdynets/README.md) · [Migration record](MIGRATION.md)
