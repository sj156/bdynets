# bdynets R package

Use these three steps to fit Adaptive GLS and forecast counts on a small network. For the current studies, go straight to the [application launchers and simulations](../GLS-paper/README.md).

<a id="installation"></a>

## Step 1. Install and load the package

Use R 4.1 or later with C and C++17 build tools. In a fresh R session, run the following once.

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("sj156/bdynets/bdynets")
library(bdynets)
packageVersion("bdynets")
```

For a local checkout, replace the GitHub installation line with `pak::pak("./bdynets")` from the repository root or `pak::pak(".")` from this folder. In later sessions, just run `library(bdynets)`.

<a id="gls-count-network-module"></a>

## Step 2. Fit a small network

This example simulates 20 observations for each of three sites. Rows are times and columns are sites. Row 1 supplies the first lag. Rows 2–16 are for fitting.

```r
set.seed(1)
Y <- matrix(rpois(60, 3), nrow = 20, ncol = 3)
A <- matrix(c(0, 1, 0, 0, 0, 1, 0, 0, 0), nrow = 3)
graph <- gls_graph(data.frame(name = letters[1:3]), A)

cfg <- gls_adaptive_control(n_iter = 160L, burn_mcmc = 80L, n_chains = 4L)
fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg, max_workers = 4L)
```

These short chains check that the software works. Set `max_workers = 1L` in both calls to run the same four chains sequentially. For the full applications, use the [eight-chain instructions](../GLS-paper/README.md).

## Step 3. Check the fit and forecast

```r
gls_diagnostics(fit)
head(gls_discount_summary(fit, margin = "level"))
gls_screen(fit)
pred <- predict(fit, rows = 17:20, max_workers = 4L)
pred$mean
gls_score(pred, Y)
```

`pred$mean` has four rows and three columns. Each row is a one-step forecast made before using that row's counts. For inference, check convergence and effective sample sizes with longer chains.

| Next task | Guide |
| --- | --- |
| Use your own panel or multiple lags | [Adaptive GLS](GLS.md#adaptive-gls) · [Application predictors](GLS.md#application-predictors) |
| Compare GLS and RE-GLS | [Matched models](GLS.md#matched-gls-and-re-gls) |
| Select lagged relationships | [Network summaries](GLS.md#network-summaries) · [GLSS example](../README.md#select-lagged-relationships-with-glss) |
| Cluster series or map a network | [graphMoDE study](../graphMoDE/README.md) · [Network data](inst/INPUT-FORMAT.md) |
| Develop the package | [Build and test](#development-and-validation) · [Numerical kernels](CPP-KERNELS.md) |

## Additional examples and reference

For Poisson and NB counts, `gls_fit_adaptive()` now defaults to RE-GLS and learns [separate level and lag discounts](GLS.md#learning-separate-level-and-lag-discounts). The lag factor defaults to 0.90–0.99 and the common level to 0.80–0.99, both in steps of 0.01. Use `lag_lower` and `level_lower` for separate bounds. Set `matched = "GLS"` to omit the contemporaneous network effects. Both models retain graph-informed shrinkage of dynamic lag coefficients. Use `matched = NULL` for the earlier adaptive AR model. The older `gls_fit_general()` option `baseline_pooling = "adaptive"` reproduces **Pooled GLS**.

<details>
<summary>Earlier GLS models, multiple lags and sampler options</summary>

### Earlier working models

The historical `baseline_pooling = "adaptive"` option of `gls_control()`
selects the simplified **Pooled GLS** working model in `gls_fit_general()`.
The workflows below retain their original fitting and prediction rules.

GLS provides edge-count shrinkage, static-plus-dynamic propagation, posterior
diagnostics, posterior amplitude screening, optional joint DSS and sequential one-step prediction. Its current
directed-grid study, learned-affinity model and PNAR benchmark interfaces are
preserved within bdynets.

```r
library(bdynets)
control <- gls_control("smoke", backend = "cpp", reference_backend = "native")
r_control <- gls_control("smoke", backend = "R", reference_backend = "R")
study_control <- gls_study_control("smoke")
```

Use `gls_fit_general()` with counts, known covariates and a graph. Supply
`pairs` for a restricted candidate dictionary. `fixed_tau` sets the global
shrinkage scale, and `affinity_model = "graph_laplace"` learns the strength of
the graph-based shrinkage weights. `gls_dss()` selects a sparse summary on
validation data. The directed-grid study has its own `gls_study_control()`.

### Multiple temporal lags

Use `gls_fit_general(..., lags = 1:2, pre_history = history)` to fit both
lags for all ordered pairs. The default remains lag one. Each source, target
and lag has its own static coefficient, loading, local scale and DSS multiplier.
All lags use the same latent state process. The graph weight is shared across
lags of the same physical pair. The model imposes no decay by temporal lag.

For your own data, define the count matrix `Y`, graph, covariate matrix `Q`, training row indices `train` and pre-sample counts `history` first. Keep only the desired rows of the dictionary.
This example includes the two most recent observations of each series
and of its incoming neighbors. The rows of `history` immediately precede
`Y`, in chronological order, with at least two rows here.

```r
pairs <- gls_all_pairs(graph, lags = 1:2)
pairs <- pairs[pairs$source == pairs$target |
               graph$A[cbind(pairs$target, pairs$source)] > 0, ]
fit <- gls_fit_general(Y, graph, Q, train_rows = train, pre_history = history,
                       pairs = pairs,
                       control = gls_control(affinity_model = "graph_laplace"))
```

The fit scales each log-count predictor on training rows. In `fit$pairs`,
`source` and `target` remain series indices and `predictor` identifies the
column of `fit$X`. Lags may be nonconsecutive and can differ by pair.
When rows omit weekends, use a named list of raw matrices such as
`lag_counts = list("1" = previous_slot, "56" = previous_week)` with
`lags = c(1, 56)` in place of `pre_history`. Each matrix must follow the
series order and row order of `Y`. The caller must align it to information
available at the forecast origin. `predict()` performs sequential one-step
forecasts. For a longer horizon, also restrict state updates to the origin.
The specialized `gls_fit()` model retains its one-lag baseline.

### Sampling and diagnostics

Both `gls_fit()` and `gls_fit_general()` use the hybrid sampler by default.
After the conditional updates it moves each free scale parameter (global
scale and, if learned, graph strength) together with local scales and
network coefficients. It then refreshes a random subset of pairs.
The prior and graph specification are unchanged. The additional
coefficient-marginalized transport remains off. To reproduce the earlier
sweep, set `gls_control(hybrid_sampler = FALSE)` and retain the original
settings. Use the same sampler when resuming a checkpoint.

Inspect `fit$chains[[1]]` for `hybrid_tau_acceptance` and
`hybrid_chi_acceptance` when those parameters are free, and for
`local_refresh_blocks` and `local_refresh_edges`. These are transition
diagnostics. Check between-chain agreement and effective sample sizes
for the scales and propagation effects separately.

By default, `gls_control()` assigns equal prior probability to the ten discount
values 0.90, 0.91, …, 0.99. Set `discount_range` to choose the endpoints of a
ten-point grid, or `discount_grid` to specify the support exactly. The
sampler updates the discount on this support using the observed training data.

```r
control <- gls_control(discount_range = c(0.85, 0.98))
control <- gls_control(discount_grid = c(0.85, 0.90, 0.97), discount_prior = c(1, 2, 1))
```

See the [GLS method guide](GLS.md) for model and benchmark settings.

</details>

<details>
<summary>Cluster six Gaussian time series with graphMoDE</summary>

## Gaussian/static graphMoDE example

```r
ids <- paste0("series", 1:6)
W <- matrix(0, 6, 6)
for (i in 1:5) W[i, i + 1] <- W[i + 1, i] <- 1
graph <- gmde_graph(W, ids, provenance = list(description = "Six-series path"))
B <- cbind(intercept = 1, contrast = c(1, 1, -1, -1))
expert <- gmde_expert("gaussian", B, prior = list(
  m0 = c(0, 0), C0 = diag(c(25, 25)),
  variance = list(shape = 2, scale = 1)
))
Y <- matrix(sin(1:24), 6, 4, dimnames = list(ids, NULL))
fit <- gmde_fit(Y, graph, K = 2, expert = expert,
                gate = gmde_gate(), mcmc = gmde_mcmc(seed = 90601))
partition <- gmde_partition(fit)
partition$psm
partition$partition
```

Use the default 100 sweeps only for software checks.
One allocation belongs to an entire series. IDs must agree between the graph
and panel. Coefficient covariance C0 is independent of observation variance;
the variance prior uses inverse-gamma shape/scale. Raw labels are retained.

Use `gmde_gate(mode = "fixed", a = 0)` for graph-free logistic-normal utilities,
or `a = 1` for forced graph guidance. Binary adaptive fits use one shared weight
and one Beta prior. Multiclass fits default to class-specific weights; use
`shared = TRUE` to tie them. K=1 omits the gate. Full graph rank is the default;
truncations expand to complete zero and tied eigenspaces and change the prior.

The static Gaussian interface takes complete panels. For dynamic Poisson
mixtures and forecasting, see `?gmde_dynamic_fit` and the
[eight-method study](../graphMoDE/README.md).

</details>

<details>
<summary>Use the shared scalar numerical kernels</summary>

## Shared scalar numerical kernels

The public `gaussian_ffbs()` and `poisson_discount_filter()` functions can be
used independently of any analysis module:

```r
set.seed(1)
draw <- gaussian_ffbs(
  c(1.1, .8, 1.3), precision = 4, innovation_variance = .05,
  transition = .95, initial_mean = 1, initial_variance = .2
)
reference <- poisson_discount_filter(
  c(2, 3, 1, 4), loadings = .2, offset = log(3), discount = .95
)
```

The Gaussian kernel handles one latent scalar observed by one or more series,
with configurable transitions, innovation variances and initial distribution.
Zero observation precision marks missing values. Generic jitter defaults to
zero; the GLS FFBS adapter requests its established jitter convention. The
Poisson routine is a Laplace discount-reference approximation with a bracketed
Brent solver, not exact filtering or a replacement for the existing GLS C
Newton reference filter.

The shared header is `inst/include/bdynets/scalar_state_space.h`. Other Rcpp
packages can declare `LinkingTo: Rcpp, bdynets`, select C++17, and include
`<bdynets/scalar_state_space.h>`. Plain C++ programs can use the same header
with `bdynets/inst/include` on their include path and supply their own
normal-draw callback. The header itself has no R dependency. Keep its adjacent
MIT license when copying it, and rebuild consumers after header changes.

See the [kernel guide](CPP-KERNELS.md) for detailed R/C++ contracts and the
[graphMoDE bridge guide](../graphMoDE/SHARED-KERNELS.md) for compatible scalar
reuse. For the current dynamic graphMoDE implementation and its multivariate
state sampler, see the [study guide](../graphMoDE/README.md).

</details>

<details>
<summary>Find source files and historical samplers</summary>

## Scripts

| R script | Responsibility |
| --- | --- |
| gmde-validation.R | Module-specific input and numerical checks |
| gmde-graph.R | Graph IDs, kernel and complete-eigenspace rank rules |
| gmde-expert.R | Gaussian/static expert specification |
| gmde-gate-spec.R | Gate settings, contrasts and white utility construction |
| gmde-gate-updates.R | Joint ESS and logit guidance MH |
| gmde-gaussian-static.R | Static Gaussian and inverse-gamma draws |
| gmde-allocation.R | Whole-series likelihoods and allocations |
| gmde-mcmc-control.R | Chain, seed and retention settings |
| gmde-fit.R | Sampler and fit metadata |
| gmde-partition.R | Co-clustering and representative partition |
| gmde-dynamic*.R, gmde-discount.R, gmde-pnar-benchmark.R | Dynamic count mixtures, discount guides, predictions and study comparisons |
| gls-api.R, gls-general-api.R | GLS controls, fitting and prediction APIs |
| gls-study-*.R, gls-simulation.R, gls-benchmark-pnar.R | Current directed-grid study, diagnostics, output and PNAR benchmarks |
| scalar-state-space.R | Reusable Gaussian FFBS and Poisson reference-filter R interfaces |
| gibbs.R, gibbs-helpers.R, all-helpers.R | Preserved historical module and utilities |

All modules are maintained directly as R scripts, with module-specific tests
under `tests/testthat/`. Internal `.gmde_*` helpers are separate from legacy
helpers. Roxygen generates NAMESPACE and man pages; litr is no longer a build
dependency. Package authorship and MIT licensing follow bdynets. Native Rcpp
adapters live in `src/` and use the installed shared header where appropriate;
the established GLS C reference implementation is retained for compatibility.

## Historical module

`gibbs_sampler()`, `summary.bdynets_mcmc()`, `plot.bdynets_mcmc()`,
`adj_rand_index()`, `best_label_accuracy()` and the existing pipe export remain
available. The historical sampler may use approximate PG draws, clipped weights
and jittered covariance calculations; it does not implement the revised
graphMoDE Poisson correction. Its preservation is not a correctness endorsement.
The Gaussian graphMoDE module never calls those numerical helpers.

The current traffic and networking imports are retained, including ggplot2,
data.table, curl and jsonlite. BayesLogit, Rcpp and parallel are required by the
integrated code. The historical beep still uses optional beepr; testthat is a
test dependency. Notebook-only libraries are not attached by loading the package.
Existing notebooks must explicitly load the libraries their analyses use.

</details>

<details>
<summary>Prepare network data and draw traffic maps</summary>

## Shared network data

The optional `network_data()` and `network_panel()` interfaces provide explicit
IDs, time-by-unit observations, exposure and missingness. Existing model APIs
are unchanged. `beijing_panel()` and `largest_panel()` feed the same
`network_view_data()` payload and `plot()` method. See the
[collaborator guide](../examples/shared-data/README.md) for migration examples
and the synthetic, no-fitting demonstration. For networks without coordinates,
use the [layout and plotting guide](inst/INPUT-FORMAT.md#draw-a-network-without-geographic-coordinates)
to draw topology, individual frames and time series.

## Traffic measurements and reported events

The [traffic examples](../examples/) prepare their source data
and pass the completed drawing inputs to the package. Their reports require
rmarkdown, knitr and Pandoc. City-traffic-M also uses Python 3 with NumPy,
pandas and PyArrow.

### Draw a requested time

Give the corresponding function the complete prepared object or its RDS path.
Select the prepared start using `time_label` or a one-based `index`. Use a
full date and time or a frame index when the same clock time occurs on more
than one date. The file extension in `output_file` selects PNG or PDF.

The following R calls use the files written by `Rscript run.R --export` after
running that command from the Beijing, PeMS Speed and Divvy case directories.
Run the calls from the repository root.

```r
library(bdynets)

traffic_flow_map(
  "examples/beijing/output/prepared-data/flow-frames.rds",
  time_label = "08:00", basemap = NULL,
  output_file = "beijing-flow.png", draw = FALSE
)

traffic_speed_map(
  "examples/pems-speed/output/prepared-data/speed-frames.rds",
  time_label = "08:00", region = "Los Angeles Area", basemap = NULL,
  speed_breaks = c(35, 40, 45, 50, 55, 60),
  output_file = "pems-speed-los-angeles.png", draw = FALSE
)

traffic_od_map(
  "examples/DivvyBike/output/prepared-data/od-frames.rds",
  time_label = "00:00", basemap = NULL,
  output_file = "divvy-od.png", draw = FALSE
)
```

The [input specification](inst/INPUT-FORMAT.md) provides runnable examples,
metadata fields and default legend rules. Locate the same guide from an
installed R session with `system.file("INPUT-FORMAT.md", package = "bdynets")`.
Flow uses seven `log1p` classes. Speed derives up to seven classes from the
complete input unless `speed_breaks` is supplied. OD computes classes from
positive drawable counts across the supplied frames.

The [background guide](inst/INPUT-FORMAT.md#prepare-an-openstreetmap-background)
shows how to prepare and reuse OpenStreetMap context via OpenFreeMap. Calculate
the coverage for the output size and layout you intend to use, then pass the
local GeoJSON or gzipped GeoJSON path as `basemap`. Road maps fit all roads in
the selected area by default. See the case README for background options.

### Run the examples

Each folder in [examples](../examples/) describes its inputs and commands.
From a case directory, run `Rscript run.R` to build its HTML
report. See each traffic case for its supported frame-time arguments.
Each PeMS report draws separate Los Angeles and San Francisco Bay Area figures
for the chosen hour. The Divvy report draws a portrait view of the selected
window and keeps the trip-count scale based on all prepared windows.

For cases with a separate output directory, add `--export` to save the
prepared series in `output/prepared-data/`
and copy the report’s map PNGs to `output/maps/`. Use `--output-dir NEW_DIRECTORY`
with `--export` to use a different destination. See the case README for its available options.

</details>

## Development and validation

From the repository root, install the suggested packages and run the tests in R.

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak("./bdynets", dependencies = TRUE)
testthat::test_local("bdynets")
```

After editing roxygen comments, run `roxygen2::roxygenise("bdynets")`.
To build and check the current package version, use the following in a Linux shell.

```sh
version=$(Rscript --vanilla -e 'cat(read.dcf("bdynets/DESCRIPTION", fields = "Version")[1])') &&
R CMD build bdynets &&
R CMD check --no-manual "bdynets_${version}.tar.gz"
```

Dated test counts and backend comparisons are available in the
[migration record](../MIGRATION.md).
