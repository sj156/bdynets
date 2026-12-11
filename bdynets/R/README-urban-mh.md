# Urban population MH modules

These modules support the [four-fit urban study](../../graphMoDE/studies/urban-mh-20261211/README.md).

- `gmde-urban-population.R`: the original synthetic data generator.
- `gmde-urban-sweep.R`: fixed-within-sweep observation designs, graph-model initialization and original MH sweep.
- `gmde-urban-mode.R`: graph-free MoDE with its original global Dirichlet weights and MH sweep.
- `gmde-urban-fullscore.R`: shared complete-score, non-self proposal and corrected allocation update; other parameter kernels are unchanged.
- `gmde_expw_conditional_hmc.R`, `gmde_expw_graph_hmc.R`, `paper-hmc.R`: existing conditional graph-parameter machinery and arbitrary-road geometry used by the recorded Exp-W fits.
- `gmde-selector-design.R`, `gmde-first-count-start.R`: reused allocation correction and first-count initialization helpers.
- `gmde-urban-parameter-traces.R`: English reporting from already saved parameter draws; no fitting.

The optimized transition density is in `../src/gmde-urban-fullscore.cpp` and is registered with six arguments in `../src/RcppExports.cpp`. It is specialized to the study's identity evolution and initial covariance. The public package's existing guide, path and emission modules are reused, not duplicated.

The allocation detailed-balance argument is conditional on fixed designs. Across-sweep design refresh and inadequate allocation mixing remain limitations. See the study's algorithm, checks and provenance before interpreting the saved results.
