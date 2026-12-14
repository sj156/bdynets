# Urban population MH modules

The [versioned implementation](urban-allocation/README.md) adds the two candidate-specific allocation steps. [All three classifications and trace plots](../../graphMoDE/studies/urban-allocation-20261214/README.md) are available side by side. The later code uses its own loader. Keep the original code below and its archive intact for independent reproduction.

## Version I · Original complete-score implementation

The [lagged urban baseline](../../graphMoDE/studies/urban-lagged-20261213/README.md) uses the same ten Poisson experts in Exp-W and MoDE. Both model configurations set `first_lag = 1`, `rho = 5` and `discount_bounds = c(0.8, 0.999)`. The narrower interval (0.9, 0.999) applies only when drawing initial discounts.

## Observation and allocation updates

For expert k, `.gmde_urban_contexts` uses an intercept followed by the log of one plus the group mean count at each of lags 1 through k. The incoming allocation determines the group totals and sizes. Empty groups have zero entries after the intercept. The design is fixed until the next sweep. Omitting `first_lag` preserves the lags 0 through k − 1 used in the [December 11 four-fit study](../../graphMoDE/studies/urban-mh-20261211/README.md).

The [complete-score kernel](gmde-urban-fullscore.R) scores all destinations with the emission, membership and affected transition terms. It excludes the current label from the proposal and applies the reverse-proposal correction. The [baseline checks](../../graphMoDE/studies/urban-lagged-20261213/scripts/check-core.R) cover both lag conventions, empty groups, history length, transition scores, balance and sequential updates.

## Source files

- `gmde-urban-population.R`: the original synthetic data generator.
- `gmde-urban-sweep.R`: fixed-within-sweep observation designs, graph-model initialization and original MH sweep.
- `gmde-urban-mode.R`: graph-free MoDE with its original global Dirichlet weights and MH sweep.
- `gmde-urban-fullscore.R`: shared complete-score, non-self proposal and corrected allocation update; other parameter kernels are unchanged.
- `gmde_expw_conditional_hmc.R`, `gmde_expw_graph_hmc.R`, `paper-hmc.R`: existing conditional graph-parameter machinery and arbitrary-road geometry used by the recorded Exp-W fits.
- `gmde-selector-design.R`, `gmde-first-count-start.R`: reused allocation correction and first-count initialization helpers.
- `gmde-urban-parameter-traces.R`: English reporting from already saved parameter draws; no fitting.

The optimized transition density is in `../src/gmde-urban-fullscore.cpp` and is registered with six arguments in `../src/RcppExports.cpp`. It is specialized to the study's identity evolution and initial covariance. The public package's existing guide, path and emission modules are reused, not duplicated.

The allocation detailed-balance argument is conditional on fixed designs. Across-sweep design refresh and inadequate allocation mixing remain limitations. See the study's algorithm, checks and provenance before interpreting the saved results.
