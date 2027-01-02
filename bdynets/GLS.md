# GLS: portable fitting and benchmark workflow

Use the [paper launchers](../GLS-paper/README.md) for Linux installation,
the three replicated experiments, raw-data applications and five executable case reports.
The package exposes reusable graph, chronological split, PNAR, static GLS, Poisson lasso,
sa-PGSS and forecast-summary routines. General GLS supports per-chain checkpoints and
selective reads from disk-backed draws.

## Adaptive GLS

By default, `gls_fit_adaptive()` uses lag one for all ordered pairs, including
own lags. Supply `lags` for a complete multi-lag design or `pairs` to restrict
the model to specific receiver, source and lag combinations. For Poisson
and NB counts the default is RE-GLS. Each log mean contains a pooled
intercept, optional calendar terms, the lag predictor, a common log
level and a network shock. Use `matched = "GLS"` to omit that shock.
Lag coefficients evolve as `B + L * beta[t]`. Standardization of log-count
lags uses training rows only. A constant training lag stays zero. Supply
calendar terms on a known scale without an intercept. For ordinary row lags,
leave at least the largest lag in rows before training, or pass those preceding
counts in `pre_history`.

```r
library(bdynets)
set.seed(1)
Y <- matrix(rpois(60, 3), 20, 3)
A <- matrix(c(0,1,0, 0,0,1, 0,0,0), 3)
graph <- gls_graph(data.frame(name = letters[1:3]), A)
# Short workflow check. Increase the budget for inference.
cfg <- gls_adaptive_control(n_iter = 160, burn_mcmc = 80)
fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg)
fit$graph[c("contrast", "delta", "rate")]
gls_diagnostics(fit)
head(gls_discount_summary(fit, margin = "level"))
gls_screen(fit)
pred <- predict(fit, rows = 19:20)  # Automatically assimilates rows 17 and 18
gls_score(pred, Y)
```

Use `matched = NULL` to fit the earlier adaptive AR model. Its optional
`graph_ar` and `level_ar` arguments
fix the graph and common-level AR coefficients separately. Each defaults to
`NULL` for estimation. Setting `graph_ar = 0` retains contemporaneous graph
dependence and removes carryover in that field. Fixed coefficients are
excluded from convergence summaries. The [Divvy working forecast](../GLS-paper/tools/adaptive-applications/divvy/README.md)
pairs this choice with slot-specific demand predictors and an online
adjustment to point forecasts. The adjustment does not modify posterior draws.

### Matched GLS and RE-GLS

Use `matched` to compare models with the same regression, discount grids,
graph-informed lag shrinkage, observation family and priors on all shared
parameters. Both models allow dynamic lag coefficients. Only RE-GLS adds
a vector of network random effects at each time. These are independent
across times by default.

Using the data and graph above, change just the model name between fits.

```r
fit_one <- function(model) {
  cfg <- gls_adaptive_control(matched = model, likelihood = "nb",
                              n_iter = 160, burn_mcmc = 80, seed = 42)
  gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg)
}
gls <- fit_one("GLS")
re <- fit_one("RE-GLS")
gls_diagnostics(re)
predict(re, rows = 17:20)
```

Let `m[t]` denote the vector of log rates from the baseline, shared
level and dynamic lags. GLS uses `exp(m[t])`. RE-GLS uses
`exp(m[t] + u[t] - sigma^2 / 2)`, where the stationary Gaussian vectors
`u[t]` have mean zero and covariance
`sigma^2 * (omega * J + (1 - omega) * K)`. Here `J` is the all-ones matrix,
`S` is the undirected binary adjacency, `D` is its degree matrix and
`K = cov2cor(solve(I + D - 0.9 * S))`. By default the standard deviation `sigma` has
a half-normal prior with scale `log(2) / qnorm(.975)`. Independently,
`omega` is uniform on (0, 1). In GLS both are stored as zero. The graph can
still guide lag shrinkage in GLS.

The correction preserves each expected rate when integrating the stationary
Gaussian effect at a fixed shared predictor. Fitting the two models separately can produce different posterior
estimates of that predictor. Rolling forecasts integrate the next innovations
in `mean` and simulate them jointly in `lambda` and `y`. For totals, sum
receivers within each draw.

#### Learning separate level and lag discounts

As of 0.3.0.9025 both models learn two discounts from the training
counts. The lag factor uses 10 values from 0.90 through 0.99 and the
common level uses 20 values from 0.80 through 0.99, both in steps of 0.01.
The independent base masses are proportional to `d^18`, the Beta(19, 1)
density evaluated on each grid. Their means are 0.9598 for the lag
factor and 0.9478 for the level. Both modes are 0.99.
The design penalty below can change the marginal prior of the lag
discount when `innovation_reference` is used.

| State | Grid and base weights | Innovation variance |
| --- | --- | --- |
| Lag factor | `discount_grid`, `discount_prior` | `(1 - d) / d` |
| Common log level | `level_discount`, `level_prior` | `level_scale^2 * (1 - d) / d` |

The sampler updates one grid at a time within MCMC. Each forecast
averages over paired posterior draws of the two discounts. Neither
discount uses test observations for training. The level starts with
mean zero and SD `level_initial_sd = 0.10`. The innovation reference SD
`level_scale = 0.35` gives an increment SD of 0.080 at discount 0.95
and 0.175 at 0.80. Increasing this scale allows larger updates even when
the discount stays near one. Smaller level discounts also allow
larger changes even if lag loadings are negligible. A common network
shock contributes to uncertainty at its own date. The updated level
carries forward into the next forecast.

```r
# The defaults apply to GLS and RE-GLS with Poisson or NB counts.
cfg <- gls_adaptive_control(matched = "GLS", likelihood = "nb")
beta_grid <- (90:99)/100
level_grid <- (80:99)/100
mass <- function(d) d^18 / sum(d^18)
stopifnot(identical(cfg$discount_grid, beta_grid),
          identical(cfg$level_discount, level_grid),
          identical(cfg$discount_prior, mass(beta_grid)),
          identical(cfg$level_prior, mass(level_grid)))
lev <- gls_discount_summary(re, margin = "level")
lag <- gls_discount_summary(re, margin = "lag", by_chain = TRUE)
joint <- gls_discount_summary(re)  # all 200 pairs, including unvisited ones
head(lev[order(-lev$probability), ])
gls_discount_summary(re, margin = "boundary")
```

The two lower endpoints are `lag_lower` and `level_lower`. At the end of fitting,
R warns once if at least 50% of the retained draws for either discount,
pooled across chains, fall within 0.02 of its lower endpoint. The two
margins are checked separately. The warning excludes fixed values and
grids contained entirely in the band. The lag band 0.90–0.92 already
contains 13.43% of the base prior, compared with 1.46% in the level
band 0.80–0.82. Compare `probability` with `base_prior` before interpreting
a flag as evidence for a wider grid. The `boundary_mass` argument adjusts
the summary threshold only. Check mixing before drawing
conclusions. If a discount is flagged, lower that bound alone for a
sensitivity fit and keep other settings unchanged. For example, use
`gls_adaptive_control(level_lower = .40)` for the level in a default
Poisson RE-GLS fit. With no flags there is no wider-grid run.

Explicit `discount_grid` and `level_discount` vectors take precedence.
The regular one-percent grids through 0.99 use the same discrete beta
rule in two-discount fits. Other supports have uniform base weights
unless supplied explicitly. Provide positive weights in grid order.
For a comparison with the same lag prior, projection and no level use
`gls_adaptive_control(level_discount = NULL, lag_lower = .90, common_loading_penalty = 1, projected_scale = log(2)/qnorm(.975))`.

A scalar grid fixes the corresponding discount. With `level_discount = 1`
each training draw contains one constant level. Fixed draw weights keep
that value constant during forecasting. To reproduce the earlier matched
application fits use `level_discount = NULL`, the original four-point
uniform lag grid and the original
`projected_scale = log(2)/qnorm(.975)` and other application controls.
Omitting both selects the older observation-dependent lag reference.
For archived workstation launchers pinned to 0.3.0.9023, keep their
matching package checkout. A new fit needs its own checkpoint directory.
The original AR, persistent network (`re_ar` nonzero or learned) and
split-total specifications use their own state dynamics.

The sampler updates the common path and its grid index with a Gaussian
proposal corrected by the count likelihood. In NB fits this step uses
the current gamma exposures. RE-GLS can also redistribute the sum of
the level and common shock by Gaussian smoothing. Each loaded chain
stores the full `level` path. The `pars` matrix contains `discount`,
`level_discount`, `level_acc`, `level_last` and `baseline_last`. The
last quantity combines the pooled intercept and level, which can largely
offset one another. Check mass at grid boundaries, mixing by chain and
sensitivity to the support before interpreting a concentrated grid.

After each one-step forecast, the new counts update the joint Gaussian
moments of the level and lag factor. GLS uses adaptive bivariate
quadrature and RE-GLS uses expectation propagation. The filtered
cross-covariance enters both the integrated mean and the joint draws.
The regression draws and their weights stay fixed.

For each training draw, let `H[i]` be the next lag loading. Holding the
next predictors and predictive variance fixed, the mean count for
receiver `i` is multiplied by `exp(change_h + H[i] * change_beta)` after
the latest observation updates the two state means. A common shift
can therefore move every forecast even when the lag factor changes
little. The realized forecast also incorporates the updated lag inputs
and the new predictive variance. Neither discount is a fixed weight
on the most recent count.

#### Shrinking the common network effect

Set `common_shrinkage = TRUE` in matched RE-GLS to let the graph
determine a reference scale for the common variance share. This option
works for Poisson and negative binomial counts, with independent or
persistent network effects. It changes one prior. There are no additional
latent variables, thresholds or tuning parameters.

```r
cfg <- gls_adaptive_control(
  matched = "RE-GLS", likelihood = "nb",
  common_shrinkage = TRUE, re_ar = "learn",
  n_iter = 160, burn_mcmc = 80, n_chains = 4, seed = 42)
fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg)
gls_diagnostics(fit)
```

For an independent model omit `re_ar`. The short example is for checking
the interface. For analysis use enough iterations to diagnose mixing.
Use a fresh checkpoint directory when changing the prior.

Let `a = sigma sqrt(omega)` and `b = sigma sqrt(1 - omega)` be the
common and graph standard deviations. For graph correlation `K`, put
`Q = inverse(K)`, `s = sum(Q)` and `w = Q 1 / s`. The average `w' u` of
the latent network log effects has variance `a^2 + b^2/s`. The common
fraction of this variance is

```
q = s omega / (1 - omega + s omega).
```

The new prior sets `q ~ Beta(1/2, 3)` independently of `sigma` and the
AR coefficient. Thus the common variance is below the graph contribution
to this average with about 95 percent prior probability. The prior shrinks
more strongly on the original share scale when the graph component
averages out more efficiently. The data update the share continuously.
The prior has no point mass at zero. The latent average differs from the
sum of counts used for network-level scoring.

The original uniform prior on `omega` remains the default. Shrinkage
can be used with the original half-normal scale or with either
`work_prior = "adaptive"` or `work_prior = "light"`. The graph-only
option already fixes the common variance at zero. The scale draws
satisfy `omega = q / (s (1 - q) + q)`. Recover `q` directly from the
stored `omega` for each draw using `s = sum(fit$graph$precision)`.

The centered and noncentered scale moves use the same transformed density.
At fixed `sigma` the adjustment to the uniform prior is
`dbeta(q, .5, 3) * s / (1 - omega + s*omega)^2`. All other priors,
the stationary covariance, the mean correction and the rolling forecast
update retain their earlier definitions.


#### Persistent network effects

For either matched count likelihood, supply `re_ar = "learn"` to estimate
one signed AR(1) coefficient for the entire Gaussian network effect.
Use a scalar strictly between −1 and 1 to fix it, or zero (the default)
to reproduce the original independent sampler and forecasts.
The older adaptive model's `level_ar` and `graph_ar` are separate options.

```r
cfg <- gls_adaptive_control(
  matched = "RE-GLS", likelihood = "nb", nb_size_prior = "epinow2",
  re_ar = "learn", re_phi_sd = atanh(.5)/qnorm(.975),
  n_iter = 160, burn_mcmc = 80, n_chains = 4, seed = 42)
ar_fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16, control = cfg,
                           re_steps = rep(1L, nrow(Y)))
subset(gls_diagnostics(ar_fit), parameter == "re_phi")
predict(ar_fit, rows = 17:20, rate_moments = TRUE)
```

The short example exercises the interface. Use longer runs to assess mixing.
With `z = atanh(phi)`, the prior is centered normal with SD `re_phi_sd`.
The default assigns 95 percent of probability to `abs(phi) < 0.5`.
For a desired prior bound `r` and tail mass `p`, use
`atanh(r)/qnorm(1-p/2)`. This leaves the marginal scale and graph
correlation priors unchanged.

Write `Sigma` for the covariance above. The first training state is
`N(0, Sigma)`. For a gap of `g` base intervals, draw the next state with
mean `phi^g * u_previous` and covariance `(1-phi^(2*g)) * Sigma`.
The log-rate correction stays `-sigma^2/2`. It preserves the stationary
marginal mean. The conditional forecast responds to the last inferred
network state. If supplied, `re_steps` contains a positive integer per
observation row. The first training entry is ignored. Otherwise all steps
are one. For example, a Friday 21:00 to Monday 00:00 gap spans 17
three-hour intervals. The time gaps apply only to the network state.
Supply actual calendar lags separately. When all observed transitions
have even gaps, the data cannot identify the sign of phi.

The sampler uses the stationary AR precision for site updates, coefficient
translations and Hamiltonian proposals. It samples the Fisher transform
after integrating the common versus graph decomposition, then restores
that decomposition using the current temporal covariance. The joint path
and discount update holds the full latent log rate fixed and uses a
tridiagonal Gaussian solve. The extra marginal Hamiltonian proposal
for independent effects is disabled in persistent fits. Use a fresh
checkpoint directory when changing the time model or prior.

In a persistent fit, `pars[, "re_phi"]` and `last` store the coefficient
and terminal uncorrected network effect for each retained draw. Preserve
their order with the other parameters. For forecasting beyond the supplied
panel, the next transition defaults to one interval. To forecast across
a gap, include the target row, its design and step count in the panel,
and end `train_rows` before that row.

#### Projected lag regularization for the matched Poisson and NB models

The default `projected_scale` with a common level is shared by both models.
Use the same control values in both fits except for `matched`.

```r
control <- function(model) gls_adaptive_control(
  matched = model, likelihood = "poisson", expanded = TRUE,
  projected_scale = log(2) / qnorm(.975)
)
fit <- gls_fit_adaptive(Y, graph, train_rows = 2:16,
                        control = control("RE-GLS"))
p <- predict(fit, rows = 17:20, rate_moments = TRUE)
range(p$rate_moments$max_share)
```

Write `H[t,i] = sum_j X[t,j] L[i,j]` for the dynamic loading of receiver
i, including all selected lags. With a positive scale s the joint
coefficient and shrinkage prior conditional on the training design gets a
factor `exp(-0.5 * sum((H/s)^4))`. This is a joint prior tilt with one
normalizing constant at fixed design and s. It preserves the original
conditional scale updates. With a level the default
`common_loading_penalty = 1` adds a second term. Let `g[t]` equal
`sqrt(k) * rowMeans(H)[t]` for k receivers. The extra log weight is
`-0.5 * common_loading_penalty * sum((g/s)^4)`, using the same effective
scale as the individual loadings. This shrinks the part of the lag
factor that mimics the common level. Loading contrasts with row mean
zero pay no extra penalty. Setting the weight to zero omits this term.

At the example scale, a loading that would
double a rate over a 1.96-unit factor displacement pays half a log unit
per occurrence. The penalty adds over training cells, so repeated large
exposures cost more. It cannot bound unseen lag combinations or arbitrary
gaps. Recheck the induced prior at a new network size and sampling rate.

The lag factor starts at a standard normal value and has independent
Gaussian increments of variance `W = (1 - delta)/delta`. Discount now
refers to a unit reference variance. This separates W from observation
curvature and count volume. One-step forecast uncertainty still includes
the preceding filtered variance. Stored `ref_m` and `ref_C` are the
unit-reference constants zero and one in this mode. Do not transfer
discount interpretations between modes.

An additional reversible move changes grid point, rescales the whole
factor trajectory and rescales loadings inversely, preserving the
linear predictor. It integrates out local scales then refreshes them on
acceptance. RE-GLS also draws the grid conditional on the combined latent
predictor by integrating the scalar path and Gaussian innovations, then
samples their allocation at that grid point. Neither update changes the
mean-one correction. Use separate checkpoint directories for different
settings. The default `projected_scale = NULL` retains the earlier model.

With a positive `projected_scale`, both matched models optionally accept
`innovation_reference`, a discount strictly between zero and one.
For example, set it to 0.95 to apply the quartic penalty to
`H * sqrt(W / W_reference)`. The penalty then stays fixed on a joint
rescaling of the trajectory, loading and innovation standard deviation.
This is a different joint prior. It does not require posterior discount
probabilities to be uniform. The sampler draws the grid conditional on
the rescaled coefficients, integrates the local scales, and refreshes them.
Use a new checkpoint directory whenever this setting changes.

For collinear training lags, the expanded GLS sampler with this option
also proposes a joint change to static regression coefficients and the
latent path every other sweep. A working Gaussian precision gives the path
shift and regression metric. The accept/reject test uses the exact Poisson
posterior. The extra step is limited to at most 384 regression coefficients
and 500,000 time-by-coefficient entries. The diagnostic `path_accept` is
an acceptance indicator on retained sweeps where `path_step` is one.
RE-GLS retains its separate Gaussian path and network allocation update.
Leaving `innovation_reference` unset preserves the original projected prior.

To limit retained iterations in memory, set `checkpoint_dir` and a small
`checkpoint_every`, then read or forecast selected draws in batches.
Calling `gls_load_draws` without a selection materializes the chain history.
The Chicago full run uses 100-sweep checkpoints and 20,000 retained
draws per chain. Its runners calculate diagnostics from disk and forecast
in batches. These settings do not change the package defaults.

New matched workstation checkpoints use zstd for posterior chunks when
R supports it. Set `options(bdynets.gls.draw_codec = "gzip")` **before**
starting a fit for readers without zstd. The saved manifest governs a
restart. Existing gzip files remain readable. Use the original engine and
launcher for pre-0.3.0.9023 jobs. Resume checks the package and R versions,
controls, draw checksums and data.

The matched sampler saves initialization summaries, training scores and
timing in its checkpoints. See `fit$chains[[1]]$timing` for initialization
and sampling seconds. A restart can restore a valid state before the
training search. The transpose optimization is limited to Apple silicon
using R's reference BLAS and default matrix arithmetic. The independent
RE filter batches covariance updates from 32 sites onward. AR filtering
uses the scalar update. Matched GLS retains the same normal draws when
skipping the unused zero-variance graph transform.

Disk-backed amplitude screens accumulate strict exceedance counts and
sums one verified chunk at a time. Summing in chunks can affect the last
decimal places of means. General GLS diagnostics use a temporary file for
large pair histories, with a 32 MiB target per batch. Allow temporary
space for three doubles per pair per retained draw across all chains.

Use `rate_moments = TRUE` to inspect per-chain means, the largest
single-draw share of each mean, and the conditional log-rate moments.
For each retained draw, `exp(location + variance/2)` gives its integrated
mean. A single simulated rate can miss the right tail. Check these moments
even if coefficient diagnostics pass. No draws or observations are clipped.

The matched pair supports Poisson and negative binomial likelihoods.
Both set the random-effect persistence to zero, disable AR-specific
interweaving and skip initial loading centering. Use separate checkpoint
directories for distinct models. Check mixing with longer chains before
drawing conclusions from the short example.

For a matched negative binomial fit use `likelihood = "nb"` with a
supported `nb_size_prior`. The likelihood given the rate has variance
`mu + mu^2/r` for size r. The default size prior remains Kowal. The
PeMS comparison uses `nb_size_prior = "epinow2"`, a half-normal prior
with SD 0.25 on the extra coefficient of variation. A single size is
shared by all sites and times within each posterior draw. Keep this
size paired with the corresponding predicted rates in scoring.

### Sampling with matched Poisson and NB models

For NB the size update integrates over the preceding Gamma exposures.
The next sampler steps use new independent Gamma exposures with shape
`y + r` and rate `mu + r`. The history update includes these exposures.
A move of the network scale keeps the Gamma exposures fixed. Conditional
on the exposures, the Poisson regression transitions leave the intended
augmented posterior invariant. The checkpoint format distinguishes the
new matched NB sampler from previous versions.

With expanded updates, at least one calendar covariate and positive
training volume, both models use the same training-only initialization
search. Candidate time paths come from residual directions, smooth
basis functions and random paths. A penalized working score ranks the
starts and includes the path curvature. These scores do not contribute
to the posterior. Chains can choose the same starting mode, even with
different random seeds. Inspect the initial scores, sign-invariant
fitted paths and between-chain mixing.

The sampler moves history slopes with receiver intercepts and lag
coefficients with their shrinkage scales. It proposes contrasts for
predictors whose squared training correlation exceeds 0.9 within a
receiver. These moves retain both terms. The regression proposal step
size freezes after the first 75% of warmup. Updates account for changes
in the discount reference density. RE-GLS also redistributes the fitted
log intensity between the regression and the network effects. Its
Gaussian path update preserves the realized predictor at every date.
The same update rules apply across data sets.

When the design contains such a correlated pair, a preconditioned
Hamiltonian proposal also moves all receivers together. The force
includes the derivative of the reference variances. For RE-GLS it
can redistribute regression changes into the network effects. For independent effects a
second proposal occasionally conditions on the realized log rates,
integrates out the Gaussian trajectory and draws the latent variables
jointly on acceptance. A separate affine move preserves the fitted
rates and integrates out local scales before refreshing them.

With more receivers than training times, the sampler additionally
moves individual lag loadings with the standardized path increments
held fixed. It corrects for the probability of selecting the lag.
With history regressors, RE-GLS can jointly move the history coefficient,
intercept location and scale, and random-effect standard deviation.

Inspect `fit$chains[[i]]$initial_summary` for starting values. In
the saved parameter matrix, `flow_accept` and `flow_eps` are present
when Hamiltonian proposals run. On a multi-point grid,
`discount_log_odds` compares the smallest discount with the best
alternative given the current coefficients and path. It is a
conditional diagnostic. A constant discount has undefined R-hat and
ESS. For a discrete grid also inspect cell frequencies, switches, and
the indicators for each cumulative split. A tied tail quantile can
make tail ESS undefined even with frequent switching. Check the
average and temporal standard deviation of each effective lag
`B + L * beta[t]` across chains. Raw loading signs can reverse
jointly with the path.

For the Chicago pilots set `expanded = TRUE` and `work_prior = "adaptive"`.
Use `likelihood = "poisson"` or `likelihood = "nb"` with
`nb_size_prior = "epinow2"` for NB. With M equal to the mean
training total, the RE prior uses `D = M * expm1(sigma^2)` and
`D / (1 + D) ~ Beta(1/2, 3)`. This shrinks toward GLS on a common
relative variance scale. It leaves the shared regression priors intact.
The graph-only sensitivity `work_prior = "graph"` fixes omega at zero.
The `"light"` sensitivity puts a half-normal prior with scale
`1/qnorm(.975)` on the square root of D. These options permit finite
nonnegative imputed lag inputs. Outcomes still require integer counts.
Use fresh checkpoint directories when changing the sampler.

### Optional moves between two separated regions

For expanded matched Poisson GLS with calendar and history regressors,
`gls_fit_adaptive(..., mode_groups = list(group1, group2))` adds an
experimental Metropolis update every eight sweeps. Each group is a
list of matrices `b`, `ell`, `calendar` and `pars` from a **separate,
completed training pilot** with the same design and ordering. Each
matrix has one row per draw. The `pars` matrix must include
`history_slope`. Combine rows from several chains when possible.
For instance, for a pilot with two well-populated regions, materialize
the draws with `gls_load_draws(pilot)` and group the rows using a
training-only summary such as `mean_fraction`. Keep the groups fixed
before the new run. This proposal does not use any forecast scores.

The update randomly chooses a direction between two fitted regression
distributions. It separates sign, scale and location from the loading
shape, moves the regression, and proposes the path with a Gaussian
approximation. The acceptance ratio uses the actual Poisson likelihood,
both proposal densities, the path prior, and the Jacobian. Local scales
are integrated out and redrawn on acceptance. The template covariance
is dense, so this option needs a separate memory check on large graphs.
The groups are included in checkpoint matching. Omitting them leaves the
standard kernel in effect. RE-GLS uses its own joint regression and
innovation moves. Check several distinct starts and keep failed runs.

### One-step filtering for matched GLS and RE-GLS

Set `likelihood = "poisson"` or `likelihood = "nb"` for the matched
filter. It applies to both matched models regardless of the
sampler settings. Each retained training draw starts with its sampled
terminal lag factor and zero conditional variance. The spread across
training draws represents uncertainty at the training cut.

At each new time, let `b` and `C` be the preceding filtered factor mean
and variance for one draw. The chosen dynamics supply the predictable
innovation variance `W`, giving a Gaussian forecast variance `R = C + W`.
For GLS and the independent RE model, with offset `a` and loading `H`, its conditional
mean count is `exp(a + H * b + H^2 * R / 2)`. The mean-one correction
for the fresh network effect cancels its contribution to this expectation.
The fitted parameters and previously filtered states can still differ
between GLS and RE-GLS.

The filter issues the forecast before using the row's counts. It then
updates the factor for later origins, including at observed times omitted
from `rows`.

- **GLS** integrates the scalar factor against the full row's count
  likelihood by quadrature centered at the posterior mode. The next
  Gaussian approximation matches the resulting mean and variance.
- **RE-GLS** starts from the joint Gaussian law of the factor and all
  receiver log rates, including the common and graph covariance. It uses
  expectation propagation, updating a Gaussian approximation to each
  count likelihood term by scalar quadrature. Each pass removes the
  previous approximation to that term before replacing it. In the
  independent case only the updated factor moments persist across times.
  With AR effects the joint mean, covariance and cross-covariance of the
  lag factor and network state persist. A forecast with log-rate mean
  `location` (including the stationary correction) and marginal variance
  `variance` uses `exp(location + variance/2)`. Joint draws use the full
  covariance. At zero network variance the filter uses the GLS update.

`predict(re)$mean` averages the integrated forecasts across the selected
draws and is independent of the simulation seed for this pair. The
`lambda` and `y` arrays simulate the full forecast factor uncertainty
and fresh innovations jointly across receivers, followed by Poisson
or NB counts. Preserve the draw index when computing network totals. These
are rolling one-step samples conditional on successive observed histories.

The Gaussian projection can lose skewness and tail information. The
RE update adds a multivariate approximation and stops with an error
if the moment iterations fail to converge. Static training draws retain
their original weights. Check training-chain diagnostics separately
and assess predictive calibration on held-out origins. For NB the filter uses the exact conditional
NB likelihood for each projection, integrating out the Gamma exposure.
The original adaptive, split and general GLS forecast procedures are
unchanged.

### A total and a conditional allocation

Use `gls_adaptive_control(likelihood = "split", graph_ar = 0)` and pass
`total = list(slot = slot, x = X, penalty = weights, size = 12, huber = .20)`
to `gls_fit_adaptive()` to fit the Divvy working likelihood. The
[Divvy runner](../GLS-paper/tools/adaptive-applications/divvy/README.md)
builds the complete application design. Existing Poisson and NB defaults
are unchanged.

The negative binomial total has a positive mean from a separate regression
within each stratum. Its mean is 0.01 plus the stratum training scale times
`log(1 + exp(5 * eta)) / 5`. The scale is the training mean with a minimum of
0.5. Supply the stratum labels and a finite time-by-predictor matrix, with no
intercept. Each stratum needs three or more training rows. The inputs are
centered within strata on training rows. Penalty weights are positive, in
column order. The intercept penalty is 0.01 around one. Each other penalty
is centered at zero. The loss for a total is negative NB log mass divided
by size, or, when `huber` is supplied, the Huber loss of the residual divided
by the training scale (apply the scaling before taking the loss). Each
penalty adds half its weight times the squared deviation. An optional
`decay` in (0, 1] geometrically downweights older responses. The default
is one. Coefficients are point estimates and update from earlier observations
during rolling prediction. Supply all desired forecast rows and their
predictors in the panel. The extra one-step interface beyond the supplied
panel is unavailable for this likelihood.

Conditional on that total, the route counts are multinomial with softmax
probabilities from the adaptive logit predictors. Each positive training total
induces one auxiliary gamma draw with shape equal to that total and rate
equal to the sum of exponentiated logits. This gives Poisson conditional
kernels for the existing adaptive lag and graph updates. A zero total has
constant allocation likelihood. A shared shift is auxiliary and cancels in
the probabilities. The discount reference uses multinomial curvature
from earlier outcomes, so it also cancels common logit shifts. Its precision
increment is the observed total times the variance of route loadings under
the reference probabilities at the updated mode. Do not interpret the
shared intercept or shift as demand.

`predict(fit)$mean` averages demand times route probabilities with
antithetic innovations. `total_mean` contains the demand means. The
`lambda` array holds conditional marginal means with one probability
sample per draw. A shared gamma shock followed by Poisson simulation
generates joint count draws in `y`. This gives the stated NB total and
conditional multinomial exactly given the forecast probabilities.
`gls_forecast_summary()` uses the NB marginal mixtures. The rolling
allocation filter is approximate. Intervals exclude uncertainty in
the fitted demand parameters.

### Application predictors

The [pilot launcher](../GLS-paper/tools/adaptive-applications/README.md)
builds each panel from archived counts. The forecast target is one step ahead.
The clock used to build the predictors can include rows omitted from the
response panel.

| Application | Lagged counts | Additional history |
| --- | --- | --- |
| Divvy weekday departures | 1, 2, 3, 4, 8 and 56 three-hour calendar slots | Weekend counts enter the lag calculation |
| Orange County PeMS | 1 and 480 workday quarter hours | Mean at that slot over the last five workdays |
| Chicago burglaries | 1 and 2 months | Mean over the preceding 12 months |

Each pilot includes own and incoming links at the specified lags. Supply raw
lagged counts as a named list, one time-by-series matrix per lag. The package
applies `log1p` and training-only scaling. The optional `history` matrix is
used as supplied, with a single shared standard normal slope. The pilots
apply `log1p` to their recent means and subtract a training-only grand mean.
Build all predictors using information available at each forecast origin.

```r
# Use two consecutive row lags on the preceding example.
ij <- which(A > 0 | diag(nrow(A)) == 1, arr.ind = TRUE)
pairs <- expand.grid(edge = seq_len(nrow(ij)), lag = c(1L, 2L))
pairs$target <- ij[pairs$edge, 1]
pairs$source <- ij[pairs$edge, 2]
fit2 <- gls_fit_adaptive(Y, graph, train_rows = 3:16, pairs = pairs, control = cfg)
fit2$pairs
predict(fit2, rows = 17:20)$mean
```

The rows of `fit$pairs` are ordered by target, lag and source. Each receiver
has an intercept followed by its static coefficients in the saved `b` block.
The `ell` and `amplitude` columns follow the dictionary directly. For an
additional time beyond the supplied response panel, pass `next_lag_counts`
as a named list of raw count vectors when the fitted lag blocks were aligned
externally. If using history, pass `next_history` on the fitted scale.

### Priors and sampling

The graph plays two roles. The binary symmetrized adjacency S gives a
correlation K by standardizing the inverse of `diag(1 + degree) - 0.9 * S`.
K governs the field and its local scale copula. Cross-lag scores default
to K. For directional information pass `graph_scores[target, source]`,
with larger scores favoring larger prior standard deviations. The score
is centered and divided by its RMS over the admitted cross-lag terms.

- Each source, target and lag combination shares its local half-Cauchy scale across B and L. The loading SD
  is 0.25 times the static SD by default. The own and cross groups have
  independent half-Cauchy global scales.
- The cross-pair SD also contains `exp(chi * score)`. For a 90th minus 10th
  percentile spread D (full range when tied), the exponential rate of chi
  is `D * log(20) / log(5)`. This gives a 5% prior chance that the ratio
  of graph multipliers exceeds five. It places no bound on individual
  coefficients or their local scales. With constant scores or
  `graph_weighting = FALSE`, chi is fixed at zero and K remains active.
- The common level starts at zero with a half-normal prior of scale 0.10
  on its innovation SD. The graph field sums to zero at each time.
  For complete single-lag designs the sampler temporarily centers loading
  rows for at most the first 30 warm-up sweeps by default. Sparse and
  multi-lag designs omit that constraint and the common source translation.
  Retained draws use unrestricted loadings on the admitted terms.

The default likelihood is direct Poisson. The NB option
`gls_adaptive_control(likelihood = "nb")` updates size marginally, then
draws gamma exposures. Calendar effects use per-column hierarchical
pooling.

For calendar, history, sparse or multi-lag designs the default sampler
initializes the baseline using training observations only. It jointly updates
calendar and lag terms and moves between centered and noncentered parameters
for the intercept and the two lag groups. Each change to the reference
variance includes its density correction. Set `expanded = FALSE` to disable
these additional moves. Extreme proposal curvature triggers a stacked QR
factorization. Small common-scale tail probabilities use log probabilities.
Use fresh checkpoint directories for this version. The sampler refuses
earlier checkpoints with a different transition or layout.

For the original adaptive model, the point forecast integrates the next
three Gaussian innovations. Its rolling filter refreshes up to four
recent states with seven sweeps per arrival. Use
`predict(fit, draws = ids)` for selected draws and
`predict(fit, rows = nrow(Y) + 1L)` for one new time, supplying
`next_covariates` when needed. Counts in a forecast row enter the
filter only after prediction. Multistep open-loop prediction and DSS
are outside this fitting interface.

Pass a fresh `checkpoint_dir` for disk-backed draws, and repeat the call
with `resume = TRUE` after interruption. The snapshot includes the RNG
state. Save the directory with the fit or use `gls_load_draws(fit)` to
materialize all draws.

### Independent chains on multiple cores

Adaptive GLS starts four chains per fit by default and schedules one
chain per worker. A worker runs its C++ transitions sequentially. The
available physical cores, scheduler and R worker limits can reduce
concurrency without reducing chain count. To share a machine, set
`max_workers = 2L` for two workers or `max_workers = 1L` when an outer
loop already distributes fits. Use `control = gls_adaptive_control(n_chains = 2)`
to reproduce historical two-chain pilots. Worker count can change on resume.

`predict()` inherits the fitting cap, accepts its own `max_workers`, and
uses the same draw-specific streams regardless of scheduling. Inspect
`fit$max_workers` and `vapply(fit$chains, function(x) x$worker_pid, integer(1))`
to check the worker pool. These are processes, not CPU affinity settings.
Unix uses forks and Windows uses local socket workers. Worker thread limits
avoid nested BLAS/OpenMP parallelism. If the parent already loaded threaded
BLAS on Unix, install optional `RhpcBLASctl` or set the BLAS thread count
to one before starting R.

Inspect split Rhat and bulk and tail ESS across chains. In particular
compare `network_rms`, `common_rms`, `state_rms` and graph persistence
`rho`. Constant chains give missing diagnostics. Do not infer component
recovery from stable point forecasts. See the [pilot protocol](../GLS-paper/README.md#adaptive-gls-pilots).

### Compatibility

The earlier specification is retained as **Pooled GLS**, a simplified
working model. Its historical `baseline_pooling = "adaptive"` option
in `gls_control()` continues to work with `gls_fit_general()`. The
general and study settings below refer to those older fitting engines.

## Network summaries

```r
# A fitted GLS model with in-memory or disk-backed draws
links <- gls_screen(fit)
subset(links, selected)
# Optional sensitivity analysis without refitting
gls_screen(fit, delta_A = 0.025, c_A = 0.8)
```

The default `selection = "amplitude"` in both control constructors uses the
training RMS of each coefficient trajectory. Each link is retained when
`mean(amplitude > delta_A) > c_A` with defaults 0.01 and 0.5. Ties are omitted.
The screen describes structure. Forecasts retain all terms. Use
`selection = "dss"` in either bundled workflow for an additional sparse
forecast or call `gls_dss()` explicitly. Paper launchers read `GLS_SELECTION`.

On a fixed 224-series network with 584 directed connections, the median time to
compute all directed hop distances fell from 0.827 s to 0.010 s across five local
runs, with identical distances. In a second fixture with 320 retained draws,
prediction requested eight draws and read eight of 80 chunks. Its additional
peak R vector heap fell from 3.62 MB to 0.81 MB, with identical fixed-seed forecasts.
These measurements cover graph construction and prediction on the indicated fixtures.
The same guide identifies the separate archive for the Divvy 970-relation result.

- **GLS** fits a continuous posterior over the candidate relationships.
- **Optional GLSS** uses validation data to select a sparse joint DSS summary of that posterior.

Historical tables may contain `BDCN full`, `Revised BDCN continuous`, or
`GLS full` for GLS, and `BDCN + DSS`, `Revised BDCN + joint DSS`, or
`GLS + DSS` for GLSS. Current post-processing scripts translate these old
labels; do not change the numerical results by hand.

## 1. Canonical code and handoff rules

The current repository separates package implementation and paper launchers:

```text
bdynets/
  bdynets/                          installable package, GLS module and Simulation 1 DGP
  GLS-paper/                        experiment drivers, application preparation and executive reports

simulation1_GLS_directed_grid/      optional legacy external benchmark project
  run_simulation.R
  benchmarks/
  postprocess_*.R
```

Use [GLS-paper/README.md](../GLS-paper/README.md) for the launchers included in
this repository. The legacy external project and its benchmark/post-processing
scripts were not present in the supplied checkout. Commands below naming that
project document its original handoff and require those external sources.
When they are available, use explicit paths:

```sh
BDYNETS=/path/to/bdynets
SIMU1=/path/to/simulation1_GLS_directed_grid

R CMD INSTALL "$BDYNETS/bdynets"
cd "$SIMU1"
Rscript install_R_dependencies.R
```

For a reproducible analysis:

1. Use exported `bdynets::` functions. Do not copy sampler functions into a new
   analysis script and do not `source()` individual files from `bdynets/R`.
2. Record `packageVersion("bdynets")`, the Git commit, and the complete control
   object for every scientific run.
3. Run a smoke check before a long chain. Smoke and quick profiles are only
   integration checks and are not reportable scientific results.
4. Keep chronological training, validation and test blocks. Validation may be
   used for DSS, early stopping or benchmark tuning; the test block is evaluated
   once and must never select a method or hyperparameter.
5. Run all benchmarks on `benchmark_data/` exported by the GLS run. Do not
   regenerate the DGP inside a benchmark.
6. Never overwrite an existing result directory unless explicitly intended.
   Give each configuration a new output name.
7. Inspect parameter-level split-`Rhat`, ESS and trace plots before interpreting
   coefficient recovery. Good prediction alone is not convergence evidence.

The package is side-effect free when loaded. Files are written only by the
study writer/orchestrator or by scripts in the simulation project.

## 2. Installation and verification

The current GLS implementation was migrated from the standalone 0.5.1 source
into bdynets 0.2.0, including its compiled C reference filter and current study
code. Source installs require Rcpp and a C++17 compiler: matching Rtools on
Windows or the usual R C/C++ build tools on Linux/macOS. No GPU or system BLAS
change is required. Current bdynets traffic and networking dependencies are
retained.

Both `gls_control()` and `gls_study_control()` default to `backend = "cpp"`.
The general and directed-grid engines share rank-one state sampling, DSS
Gram matrices, rolling prediction and a grouped NB size likelihood. For the
corresponding R comparisons, set `backend = "R"`. General fits select the
reference filter separately. The default `reference_backend = "native"`
uses the safeguarded C filter. Selecting `"R"` also switches prediction to
the stepwise R loop. The study uses its own bounded Newton reference
update and time-zero variance convention. Multi-factor study fits retain
their matrix recursions. Old study controls without a backend use R.

Each NB chain caches the number of training counts above each positive
integer. The integer gamma ratio in the log likelihood can then be summed
once per count level for every proposed size. The slice update keeps the
same prior and Jacobian. Large count ranges and extreme parameters use
`dnbinom` for the entire slice. Histogram caches are rebuilt from training
data on restart. Poisson working sizes never enter the DSS weights.

Install the package on each worker before running the launchers. Keep the
same package revision and backend when resuming a chain. See the
[shared C++ kernels](CPP-KERNELS.md) for the independent interfaces.

The [migration record](../MIGRATION.md) identifies the revision used for the
historical package check.

The fast implementation retains the model, priors, full candidate dictionary,
block size, iteration counts and MH covariance correction. Gaussian target
proposals share one design per sweep, form symmetric weighted Gram matrices,
and reuse one Cholesky factor for both the conditional mean and innovation;
they do not form a matrix inverse. The compiled weighted solve calls R's
LAPACK and BLAS directly, retaining diagonal jitter retries. The collapsed
discount update runs the forward and backward recursions in C++ with the
same time-zero convention. These kernels launch no workers. For single-core
timings, set the BLAS thread limit to one before starting R and use
`n_chains = 1L, parallel_chains = FALSE`. General-data reference filtering uses a
bracketed, safeguarded scalar solver in C with a tighter root tolerance than
the retained R implementation. `gls_control(reference_backend = "R")` selects
the original R reference solver for numerical comparisons. Simulation 1 keeps
its own reference update and numerical-limit settings, while sharing the
optimized Gaussian proposal and batched network products.

General and study predictions batch deterministic network products per draw.
Forecasts still precede assimilation of the current counts. Caching does not
cache a data-dependent posterior across draws or reuse target-specific weights
or prior precisions. Different BLAS reduction orders and tighter scalar roots
can change floating-point results and eventually individual MCMC paths; they
do not imply an identical bit-for-bit chain. Compare conditional calculations,
convergence, ESS per second and predictive uncertainty, rather than acceptance
alone. The finite-shape count approximation and one-sweep online assimilation
are unchanged.

The package requires R 4.1 or newer. BayesLogit, Rcpp and parallel are required
alongside the existing bdynets imports. ggplot2 remains a package import;
external study figures may additionally use patchwork.

```sh
R CMD INSTALL /path/to/bdynets/bdynets
Rscript /path/to/simulation1_GLS_directed_grid/install_R_dependencies.R
```

Verify the installed copy rather than assuming R is loading the edited source
directory:

```sh
Rscript -e 'library(bdynets); packageVersion("bdynets"); find.package("bdynets")'
Rscript -e 'library(bdynets); print(gls_study_control("full"))'
```

Python is needed only for STGCN and Graph WaveNet:

```sh
cd /path/to/simulation1_GLS_directed_grid
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

On Windows, activate with `.venv\Scripts\activate`. Current requirements are
`numpy>=1.24`, `pandas>=2.0`, and `torch>=2.1`.

## 3. Fit one observed count-network data set

For a new data set use `gls_fit_general()`. By default it includes all ordered
source-target pairs, including self, physically adjacent, multi-hop and
unreachable pairs. Supply `pairs` to fit a restricted dictionary such as the
projected Divvy self and one-hop links. The older `gls_fit()` interface models
the local domain separately.

### Choosing the observation model

Use one of the following controls with `gls_fit_general()`. The same
arguments work with `gls_study_control()` for `gls_fit_study()`.

```r
poisson <- gls_control(likelihood = "poisson", dss_weight = "fisher")
kowal <- gls_control(likelihood = "nb", nb_size_prior = "kowal")
epinow2 <- gls_control(likelihood = "nb", nb_size_prior = "epinow2")
```

The general control defaults to Poisson. The study control defaults to NB
with the Kowal prior. Both use the same Poisson reference filter for state
evolution. Poisson fitting uses finite working sizes for Gaussian augmentation
and Poisson probabilities for prediction. The older `gls_fit()` interface
only supports Poisson.

For NB, the variance is `mu + mu^2/r`. The Kowal prior is half-Cauchy
with scale 10 on the shared size `r`. The EpiNow2 alternative is half-normal
with scale 0.25 on `1/sqrt(r)`. The sampler stores `nb_size` on the size
scale for both choices. Pair each size with the corresponding intensity
draw when computing predictive probabilities and intervals.

Both named priors default to `dss_weight = "fisher"`. This weights
log-mean reconstruction by `mu/(1 + mu/r)` for NB and by `mu` for Poisson.
The software bounds the log mean before computing the weight. Use
`"intensity"` to weight by `mu` under either model. Unit weights are
`"equal"` for general fits and `"uniform"` for study fits. The default
validation criterion scores the fitted predictive mixture separately from
the quadratic reconstruction loss.

The resolved control stores the family via `nb_size_prior`. NULL selects
Poisson. An explicit `c(median = 200, log_sd = 1.5)` retains the earlier
lognormal size prior and defaults to intensity weighting. Check launchers
that set these arguments explicitly before comparing runs. Use a fresh
fit for each likelihood or size prior.


Since version 0.5.0, the general interface reuses Simulation 1's conditional
Gaussian pCN target proposal. It accepts/rejects small target blocks separately,
retains the full reference-covariance density correction, and adapts the pCN
step during burn-in only. General fits use the supplied covariates. The default
`affinity_model = "fixed"` takes weights from the candidate table.
`affinity_model = "graph_laplace"` learns the strength of a graph-derived score.
Use a positive `fixed_tau` to fix global shrinkage, or leave it at `NULL` to
sample the global scale.

For the graph-error experiment, the study driver passes the following sampler
options to `gls_fit_general()` through its `control` argument.

```r
study1_control <- gls_control(
  n_chains = 4L,
  n_iter = 17000L,
  burn_mcmc = 2000L,
  thin = 1L,
  discount_range = c(0.90, 0.99),
  discount_update = "collapsed",
  local_prior_refresh = TRUE,
  global_scale_interweave = TRUE,
  global_scale_transport = TRUE
)
```

Each discount has prior probability 0.10. At each sweep the sampler multiplies
each prior weight by the augmented-data likelihood with the factor path
integrated out, normalizes the ten weights, and draws the discount. It then
draws the factor path conditional on that value. The local refresh jointly
proposes the local scale and coefficients for selected lag pairs. The global
update holds the local scales and the coefficients divided by the global scale
fixed. It proposes a new global scale using a slice update on the count
likelihood and corrects for the factor-path density. A complementary update
uses the Pólya–Gamma augmented likelihood to integrate out the lag coefficients
when proposing the global scale. It moves each coefficient to the same
standardized position under its new Gaussian conditional distribution and
applies the factor-path correction. The Study 1 neighbor-recovery screen uses
up to 600 chain-balanced training-posterior draws to estimate, for each
cross-site pair, the probability that its total coefficient trajectory has
RMS above 0.01. A probability above 0.5 selects the pair. For sparse forecasts,
`gls_experiment_dss(fit, validation_rows, keep_own = TRUE)` keeps each
fitted own-lag contribution in every candidate and penalizes cross-site links. [Experiment 1 settings](../GLS-paper/study1-README.md)

The main controls are `static_target_block_size=4L`,
`static_pcn_initial_step=0.8`, `static_pcn_target_acceptance=0.25`, and the
corresponding `static_pcn_adapt_rate`, `static_pcn_min_step`, and
`static_pcn_max_step`. Use `fit$coefficient_trace` to inspect per-iteration
accepted/proposed target blocks and the applied/next step size. Step adaptation
stops at `burn_mcmc`. `startup_*` controls stop chains with no meaningful
coefficient movement or unstable factors.

Default starting values use training means, nonzero loadings, and the
reference-filter state means. `initial_loading_sd=0.01` and `initial_tau=0.05`
are starting-value controls, not changes to the prior. An explicit
`initialization="full_glm"` uses unrestricted-GLM baseline/static starts, which
can be unstable on sparse, high-dimensional OD data. All-zero training series
are supported using a positive prior-center floor of `0.5/length(train_rows)`;
their counts remain zero. An explicit `means` argument overrides the default.

Each sweep still updates every target and keeps the complete source-target
candidate domain. Target blocking is a sampler choice, not an edge-screening
rule. Existing result directories must not be overwritten when changing this
sampler configuration.

### 3.1 Required inputs

- `Y`: a `T x K` matrix of finite nonnegative integer counts. Columns are
  directed edges/series and rows are consecutive times.
- `edges`: a `K`-row data frame containing at least `id`, `name`, `from`, and
  `to`. Its row order must exactly match the columns of `Y`.
- `A`: a `K x K` directed physical adjacency matrix. The convention is
  `A[target, source]`; `A[a,b]=1` means source edge `b` can feed target edge
  `a` in one physical step.
- `W`: the row-normalized version of `A`, with zero rows left at zero.
- `Q`: a finite `T x p` matrix of known time covariates. Do not add an
  intercept: GLS estimates a static edge-specific baseline `alpha_a`. For a
  period `P` and Fourier order two, use `cos(2*pi*t/P)`, `sin(2*pi*t/P)`,
  `cos(4*pi*t/P)`, and `sin(4*pi*t/P)`.
- Consecutive training, validation and test row indices. A standard split is
  `2/3`, `1/6`, `1/6`.

The package transforms lagged counts with `log1p()`, then centers and scales
them using the training block only. The frozen transformation is reused for
DSS and sequential prediction.

### 3.2 Complete custom-data example

```r
library(bdynets)

# Rows are time; count columns must be in the same order as edges$name.
count_table <- read.csv("counts.csv", check.names = FALSE)
Y <- as.matrix(count_table[, -1, drop = FALSE])
storage.mode(Y) <- "double"

edges <- read.csv("directed_edges.csv", check.names = FALSE)
A <- as.matrix(read.csv("physical_A.csv", check.names = FALSE))
storage.mode(A) <- "double"
W <- A
rs <- rowSums(W)
W[rs > 0, ] <- W[rs > 0, , drop = FALSE] / rs[rs > 0]

stopifnot(
  ncol(Y) == nrow(edges),
  identical(dim(A), c(ncol(Y), ncol(Y))),
  identical(as.character(edges$name), colnames(Y))
)

graph <- structure(
  list(edges = edges, A = A, W = W),
  class = c("gls_graph", "list")
)

T <- nrow(Y)
t <- seq_len(T)
period <- 300
Q <- cbind(
  cos1 = cos(2 * pi * t / period),
  sin1 = sin(2 * pi * t / period),
  cos2 = cos(4 * pi * t / period),
  sin2 = sin(4 * pi * t / period)
)

n_train <- floor(2 * T / 3)
n_validation <- floor(T / 6)
train <- seq_len(n_train)
validation <- n_train + seq_len(n_validation)
test <- seq.int(n_train + n_validation + 1L, T)

control <- gls_control(
  "default",
  n_iter = 5000L,
  burn_mcmc = 4000L,
  n_chains = 3L,
  parallel_chains = TRUE,
  predictive_draws = 600L,
  discount_grid = c(0.90, 0.95, 0.98, 0.995),
  discount_prior = rep(0.25, 4L),
  delta_A = 0.01,
  c_A = 0.50,
  dss_weight = "intensity",
  dss_n_lambda = 100L,
  dss_validation_draws = 150L,
  dss_max_draws = 600L,
  dss_predictive_tolerance = 0.01
)

pairs <- gls_all_pairs(graph, control)
fit <- gls_fit_general(
  Y = Y,
  graph = graph,
  covariates = Q,
  train_rows = train,
  pairs = pairs,
  label = "GLS",
  control = control
)

diagnostics <- gls_diagnostics(fit)
screen <- gls_screen(fit)
# Optional projection for the additional GLSS forecast below
dss <- gls_dss(fit, validation_rows = validation, control = control)

prediction_gls <- predict(
  fit,
  rows = test,
  conditioning_rows = validation,
  label = "GLS",
  control = control
)

prediction_glss <- predict(
  fit,
  rows = test,
  conditioning_rows = validation,
  d = dss$d,
  label = "GLSS",
  control = control
)

score_gls <- gls_score(prediction_gls, Y, signal = 0, control = control)
score_glss <- gls_score(prediction_glss, Y, signal = 0, control = control)

print(fit)
print(dss)
print(rbind(score_gls, score_glss))
print(subset(diagnostics, !Converged))

saveRDS(
  list(
    control = control,
    graph = graph,
    pairs = pairs,
    fit = fit,
    diagnostics = diagnostics,
    screen = screen, dss = dss,
    prediction = list(GLS = prediction_gls, GLSS = prediction_glss)
  ),
  "gls_analysis.rds"
)
```

For real data the latent DGP intensity is unknown. `gls_score()` therefore
uses counts for scoring; do not interpret its `RMSEIntensity` field as recovery
of an unobserved true intensity. Report Poisson deviance, count MAE, predictive
interval calibration, and application-specific validation metrics.

## 4. Simulation 1 through the installed package

The formal design uses a `3 x 3` node grid, 24 directed road segments, all
`24^2=576` ordered pairs, and signal levels `q=0,0.10,0.15`. The DGP has a
static edge baseline, two Fourier harmonics with period 300, and sparse self,
one-hop, two-hop and far/unreachable propagation. The identifiable network
trajectory is

```text
theta_ab,t = theta_bar_ab + L_ab beta_t.
```

The DGP is in `bdynets/R/gls-simulation.R`. Public orchestration functions are
`gls_study_control()`, `gls_study_design()`, `gls_simulate_grid()`,
`gls_fit_study()`, `gls_dss()`, and `gls_run_grid_study()`.

### 4.1 Smoke check

Run the [Linux smoke example](../GLS-paper/README.md#directed-grid-simulation)
from the repository root. It generates data and exercises plan, run and report.

### 4.2 Current full run

After installation, inspect the full study budget from the repository root.

```sh
Rscript --vanilla GLS-paper/run_simulation.R --action=plan --profile=full
```

To fit the study, use the simulation launcher's run command with
`--profile=full` and a fresh external output directory.

Current `gls_study_control("full")` settings are:

| Component | Setting |
|---|---|
| data and split | `T=1800`; train 1:1200; validation 1201:1500; test 1501:1800 |
| graph | 24 directed segments; 576 ordered candidate pairs |
| signal grid | `0`, `0.10`, `0.15` |
| baseline/seasonality | static edge-specific `alpha`; Fourier order 2; period 300 |
| latent rank | 1 |
| covariance discount | grid `0.90,0.95,0.98,0.995`, uniform prior |
| MCMC | 3 parallel chains; 5000 iterations; burn-in 4000; thin 1 |
| retained draws | 1000 per chain, 3000 total before balanced subsampling |
| GLS prediction | 600 balanced posterior draws |
| shrinkage | learned affinity dictionary; `c_ell=0.25`; global half-Cauchy prior scale 1; `chi ~ Gamma(1,1)` |
| observation model | NB with a shared size and the Kowal prior. Poisson uses time-adaptive working sizes for fitting. |
| Default amplitude screen | amplitude threshold `delta_A=0.01`; cutoff `c_A=0.5` |
| Optional GLSS path | Fisher-weighted, 100 penalties; min ratio `1e-4`; max 600 posterior draws |
| Optional GLSS validation | 150 draws; predictive tolerance `0.01`; every distinct support (`stride=1`) |
| convergence flags | split-`Rhat <= 1.01`; ESS `>=400` |

The two cutoffs determine the default network summary. Optional GLSS uses its own validation criterion.

### 4.3 Existing manuscript result versus current default

The saved manuscript directory
`output/full_mcmc5000_burn4000_all_benchmarks` was produced with the same
5000/4000 three-chain setup but an earlier DSS post-processing choice:

```text
dss_predictive_tolerance = 0.007
dss_path_eval_stride     = 4
```

The current package default is `0.01` and `stride=1`. The archived run used
signals 0, 0.10 and 0.20. To apply its DSS settings to the current
0.15 design, use a new output directory:

```r
library(bdynets)
control <- gls_study_control(
  "full",
  n_iter = 5000L,
  burn_mcmc = 4000L,
  n_chains = 3L,
  signal_grid = c(0, 0.1, 0.15),
  selection = "dss", dss_predictive_tolerance = 0.007,
  dss_path_eval_stride = 4L
)
gls_run_grid_study(
  control,
  output_dir = "output/reproduce_manuscript_dss007_stride4"
)
```

Sensitivity presets exist but are never run implicitly:

```r
names(gls_study_sensitivity_presets())
control <- gls_study_control(
  "full",
  sensitivity = "graph_laplace_tau0001"
)
```

## 5. Method-neutral benchmark data

Every GLS study run exports:

```text
benchmark_data/
  counts_signal_*.csv
  intensity_signal_*.csv
  fourier_signal_*.csv
  directed_edges.csv
  physical_A.csv
  physical_W.csv
  chronological_split.csv
```

All benchmark scripts read these files. This guarantees the same realization,
edge ordering, covariates and chronological split. True intensity files are
used only to compute simulation metrics; they are never training inputs.

The supplied sa-PGSS and deep-learning runners are Simulation 1 adapters, not
general real-data APIs: they expect the CSV contract above and read the latent
intensity file only when calculating simulation RMSE. For observed data, keep
the same model, split and validation logic but remove the true-intensity input
and `RMSEIntensity`; do not manufacture a latent intensity file. Report metrics
against observed counts instead. Any reusable real-data adapter should be added
as a new script without changing the archived Simulation 1 runner.

## 6. Benchmark methods: sources and formal parameters

### 6.1 PNAR(1) and PNAR(2)

Implementation: `bdynets/R/gls-benchmark-pnar.R`.

Reference family: Poisson network autoregression of Armillotta, Fokianos and
coauthors. This is a local implementation for the directed-road experiment,
not copied author software.

For each target edge, a Poisson GLM is fit on rows 1:1200.

- PNAR(1): intercept, four Fourier covariates, one self lag, and one
  physical-network lag `W`.
- PNAR(2): all PNAR(1) terms plus second-lag self and second-lag `W` terms.
- `W` is the physical row-normalized directed matrix, with target rows and
  source columns.
- There is no `W+W^2` diagnostic and no edgewise unrestricted Poisson method.
- No hyperparameter is tuned. Test prediction is rolling one step ahead using
  observed lagged counts and known Fourier covariates.

PNAR runs automatically inside `gls_run_grid_study()`.

### 6.2 sa-PGSS

Implementation: `benchmarks/run_sa_pgss.R`.

Reference: Irie, Glynn and Aktekin (2022), state-augmented Poisson-gamma
state-space model, DOI `10.1214/21-AOAS1505`.

No public author implementation was located. The included code is an
independent paper-based reproduction, not author-released code. It uses an
edge-specific Gamma-Beta rate evolution, a stationary AR(1) process for the
logit discount state, and a bootstrap particle filter. It does not use graph
neighbors, other edge counts or Fourier covariates.

| Setting | Value |
|---|---|
| prior Gamma shape | 1 |
| initial mean window | first 24 observations |
| tuning particles | 300 |
| final particles | 2000 |
| discount-centre grid | `0.70,0.75,0.80,0.90,0.95,0.98,0.995` |
| AR coefficient grid | `0.50,0.80,0.95` |
| innovation SD grid | `0.02,0.05,0.15,0.30` |
| candidates | 84 per edge and signal |
| tuning criterion | edge-specific validation log predictive density on 1201:1500 |
| test protocol | rolling one-step prediction on 1501:1800; score before updating |
| seed | 20260912 plus deterministic signal/candidate offsets |

Exact edge-specific selections are saved in
`sa_pgss_benchmark/sa_pgss_selected_hyperparameters.csv`.

### 6.3 STGCN

External source snapshot:
[`VeritasYin/STGCN_IJCAI-18`](https://github.com/VeritasYin/STGCN_IJCAI-18),
commit `4ab75ab69af354d6a0ab86aefa082d389b187127`, BSD-2-Clause.

The snapshot is stored in `benchmarks/external/STGCN_IJCAI-18/`. Because it is
TensorFlow 1 code, the executable adapter in
`benchmarks/run_deep_benchmarks.py` is a PyTorch translation of the two
ST-Conv blocks, Chebyshev graph convolution, temporal GLU layers and output
head.

Formal settings:

- 12 lagged counts; input channels are one standardized count channel plus
  `cos1`, `sin1`, `cos2`, and `sin2`;
- symmetrized physical edge graph with self loops; Chebyshev order 3;
- two ST-Conv blocks, dropout 0.30, batch size 64;
- Adam, learning rate `1e-3`, weight decay `1e-4`;
- standardized L1 loss, gradient norm clipped at 5;
- maximum 180 epochs, patience 24, validation count MAE for early stopping;
- deterministic seed 20260911 plus the signal offset;
- point forecasts are scored by their errors and plotted as a line.

For the stored formal run, selected epochs for `q=0,0.1,0.2` were 22, 13 and
19; the model had 214,049 trainable parameters.

### 6.4 Graph WaveNet

External source snapshot:
[`nnzhan/Graph-WaveNet`](https://github.com/nnzhan/Graph-WaveNet), commit
`6b162e80c59a1d494809252eca055cff93dc66b1`, MIT.

The adapter imports vendored author `model.py`. Three legacy `Conv1d` calls
that receive two-dimensional kernels and four-dimensional tensors were changed
mechanically to `Conv2d`; topology and forward equations are otherwise
unchanged. Data loading and evaluation are in
`benchmarks/run_deep_benchmarks.py`.

Settings shared with STGCN are history 12, the same five input channels, batch
size 64, dropout 0.30, Adam `1e-3`, weight decay `1e-4`, L1 loss, maximum 180
epochs, patience 24, and validation-MAE early stopping. Model-specific settings
are:

- physical forward and reverse supports plus adaptive adjacency;
- 4 blocks and 2 layers per block;
- residual channels 32 and dilation channels 32;
- skip channels 256 and end channels 512;
- deterministic base seed 20260911 plus model and signal offsets;
- point forecasts are scored by their errors and plotted as a line.

For the stored formal run, selected epochs for `q=0,0.1,0.2` were 25, 14 and
25; the model had 300,193 trainable parameters.

External provenance and compatibility changes are recorded in
`benchmarks/external/SOURCE_VERSIONS.md`. Keep each external license file when
copying the project.

## 7. Complete benchmark pipeline in the external Simulation 1 archive

From `simulation1_GLS_directed_grid`:

```sh
# Integration check only
./run_all.sh smoke

# Full run; use a fresh explicit directory
./run_all.sh full "$PWD/output/full_current_all_benchmarks"
```

The full pipeline runs:

1. GLS, GLSS, PNAR(1), and PNAR(2) through the installed `bdynets` package;
2. sa-PGSS from exported benchmark data;
3. STGCN and Graph WaveNet from the same exported data;
4. combined performance tables and prediction figures.

If GLS has already finished, do not rerun MCMC:

```sh
./run_benchmarks_only.sh full /absolute/path/to/existing/result
```

Equivalent individual commands, useful on Windows, are:

```sh
Rscript benchmarks/run_sa_pgss.R \
  --signals=0,0.10,0.15 \
  --result-dir=/absolute/path/to/result

python benchmarks/run_deep_benchmarks.py \
  --signals 0 0.10 0.15 \
  --result-dir /absolute/path/to/result \
  --device cpu

Rscript benchmarks/combine_benchmark_results.R \
  --result-dir=/absolute/path/to/result
```

## 8. Rebuild figures from the external Simulation 1 archive

Run these scripts in order because the seven-method plot reads the table made
by the first script:

```sh
Rscript postprocess_prediction_figures.R \
  --result-dir=/absolute/path/to/result --edge=8

Rscript postprocess_all_benchmark_predictions.R \
  --result-dir=/absolute/path/to/result \
  --benchmark-result-dir=/absolute/path/to/result \
  --edge=8

Rscript make_manuscript_validation_figures.R \
  --result-dir=/absolute/path/to/result \
  --benchmark-result-dir=/absolute/path/to/result \
  --paper-figure-dir=/absolute/path/to/paper/figure \
  --neighbor-edge=e8 \
  --neighbor-signals=0.1,0.15
```

These scripts reuse saved posterior draws and predictions. They do not refit
GLS, GLSS or the benchmarks. The neighbor plot uses source-to-target direction,
marks the target with a thick black outline, and distinguishes true positives,
false positives and false negatives.

## 9. Main package interfaces

| Function | Purpose |
|---|---|
| `gls_control()` | Configure a general/custom-data GLS analysis |
| `gls_grid()` | Construct the directed square-grid graph used in examples |
| `gls_all_pairs()` | Build the complete ordered source-target dictionary |
| `gls_fit_general()` | Fit GLS to arbitrary counts and known covariates |
| `gls_diagnostics()` | Parameter-level split-`Rhat`, ESS and convergence flags |
| `gls_screen()` | Report RMS exceedance probabilities and selection |
| `gls_dss()` | Select the joint validation-controlled sparse summary |
| `predict()` | Sequential one-step GLS or GLSS prediction |
| `gls_score()` | Predictive scoring |
| `gls_study_control()` | Configure Simulation 1 |
| `gls_study_design()` | Freeze graph, affinity features and active truth |
| `gls_simulate_grid()` | Generate one Simulation 1 scenario |
| `gls_fit_study()` | Fit the Simulation 1 GLS model |
| `gls_run_grid_scenario()` | Run GLS, optional GLSS and PNAR for one signal |
| `gls_run_grid_study()` | Run all signals and export benchmark data |
| `gls_write_grid_study()` | Write tables, figures and serialized results |
| `gls_plot_neighbor_recovery()` | Compare true and selected source neighborhoods |

## 10. Output checklist

Before handing a result to another computer or writing the paper, preserve:

- `configuration.R` or the serialized control object;
- one `scenario_results.rds` per signal;
- `tables/predictive_performance.csv`, `pair_selection.csv`, `DSS_path.csv`,
  `MCMC_convergence.csv`, and sampler-acceptance tables;
- `benchmark_data/`;
- benchmark manifests, selected hyperparameters and checkpoints;
- post-processing scripts and source-version files;
- the Git commit and any uncommitted patch used for the run.

Do not infer that a run is reproducible merely because the final CSV was
copied. The configuration, posterior objects, benchmark inputs, external
source commits and preprocessing code are all part of the computational
result.

### Experimental shrinkage toward time-invariant lags

With matched Poisson or NB GLS and RE-GLS, the optional argument
`dynamic_shrinkage = TRUE` learns a common standard deviation ratio
for the dynamic loadings. Supply both `projected_scale` and
`innovation_reference`. A smaller ratio favors time-invariant slopes.
The rolling lags, calendar, history and RE-GLS innovations keep their
usual definitions. The default remains `FALSE`.

```r
control <- gls_adaptive_control(
  matched = "RE-GLS", likelihood = "poisson", expanded = TRUE,
  work_prior = "adaptive", projected_scale = log(2) / qnorm(.975),
  innovation_reference = .95, dynamic_loading_scale = .25,
  dynamic_shrinkage = TRUE
)
```

Write the lag slope as B + L times the state. Conditional on the pair
scale s, use standard deviations s for B and c times s for L. The base
prior for c is uniform from zero to `dynamic_loading_scale` before the
joint design tilt. It has no point mass at zero. The loading update
conditions on the current local scales. A further joint discount move
preserves the predictor and the product c times the innovation standard
deviation. Examine `loading_scale` for c, `innovation_ratio` for that
product and `varying_rms` for the actual variation in lag slopes. Review
discount occupancy across chains as well. Use fresh checkpoint paths.
