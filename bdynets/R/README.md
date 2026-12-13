# bdynets R source

## Urban time-series clustering

The [implementation guide](README-urban-mh.md) connects the Exp-W and MoDE functions to the [lagged simulation, results and traces](../../graphMoDE/studies/urban-lagged-20261213/README.md). The study uses past counts at lags 1 through k, complete-score non-self MH, a path proposal multiplier of 5 and baseline discounts in (0.8, 0.999).

| Operation | Source |
|---|---|
| Construct the observation vectors and initialize Exp-W | [gmde-urban-sweep.R](gmde-urban-sweep.R) |
| Initialize graph-free MoDE and update global weights | [gmde-urban-mode.R](gmde-urban-mode.R) |
| Propose and correct allocation changes in both models | [gmde-urban-fullscore.R](gmde-urban-fullscore.R) and [native transition score](../src/gmde-urban-fullscore.cpp) |
| Plot parameter traces | [gmde-urban-parameter-traces.R](gmde-urban-parameter-traces.R) |

Study-specific choices are recorded in the [Exp-W](../../graphMoDE/studies/urban-lagged-20261213/config/graph.json) and [MoDE](../../graphMoDE/studies/urban-lagged-20261213/config/mode.json) configurations. The [earlier study](../../graphMoDE/studies/urban-mh-20261211/README.md) retains its original lag convention. See the [package directory](../) for other model families and shared utilities.
