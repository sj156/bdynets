# bdynets R source

## Urban time-series clustering

[Simulation results for all five versions](../../graphMoDE/README.md) · [Algorithm and notation](README-urban-mh.md) · [Fixed-input tests](../../graphMoDE/studies/urban-allocation-20261214/REPRODUCE.md)

Exp-W and MoDE share the following allocation updates. The graph gate uses spatial fields. MoDE uses one vector of mixture weights.

| Version | Source in this directory | Update |
| --- | --- | --- |
| V0 | [Exp-W](gmde-urban-sweep.R), [MoDE](gmde-urban-mode.R) and [transition correction](gmde-selector-design.R) | Propose from emission and membership weights, allowing the current label |
| I | [Original complete score](gmde-urban-fullscore.R) and [sweep](gmde-urban-sweep.R) | Hold lag designs fixed within the scan |
| II | [Candidate designs](gmde-urban-candidate.R) | Rebuild the designs for each proposed membership |
| III | [Joint label and path update](gmde-urban-transport.R) and [block solver](gmde_urban_transport.cpp) | Transform both affected paths with the label |
| IV | [Whole-group order move](gmde-urban-transport.R) and [shared sweep](gmde-urban-candidate.R) | Attempt one lag-order change after the version III scan |

For V0, call `.gmde_urban_sweep` for Exp-W or `.gmde_urban_mode_sweep` for MoDE. Both use `.gmde_urban_contexts` with `first_lag = 1` in this comparison. [Matched V0 and I results](../../graphMoDE/studies/urban-allocation-20261214/README.md#original-allocation-rule).

Use `.gmde_urban_candidate_sweep` with `joint=TRUE, order_mass=0.5` for IV. Omitting `order_mass` retains the version III scan when `joint=TRUE`. Study scripts, configurations and figures live under [graphMoDE](../../graphMoDE/).

## Original lagged implementation


The [implementation guide](README-urban-mh.md) connects the Exp-W and MoDE functions to the [lagged simulation, results and traces](../../graphMoDE/studies/urban-lagged-20261213/README.md). The study uses past counts at lags 1 through k, complete-score non-self MH, a path proposal multiplier of 5 and baseline discounts in (0.8, 0.999).

| Operation | Source |
|---|---|
| Construct the observation vectors and initialize Exp-W | [gmde-urban-sweep.R](gmde-urban-sweep.R) |
| Initialize graph-free MoDE and update global weights | [gmde-urban-mode.R](gmde-urban-mode.R) |
| Propose and correct allocation changes in both models | [gmde-urban-fullscore.R](gmde-urban-fullscore.R) and [native transition score](../src/gmde-urban-fullscore.cpp) |
| Plot parameter traces | [gmde-urban-parameter-traces.R](gmde-urban-parameter-traces.R) |

Study-specific choices are recorded in the [Exp-W](../../graphMoDE/studies/urban-lagged-20261213/config/graph.json) and [MoDE](../../graphMoDE/studies/urban-lagged-20261213/config/mode.json) configurations. The [earlier study](../../graphMoDE/studies/urban-mh-20261211/README.md) retains its original lag convention. See the [package directory](../) for other model families and shared utilities.
