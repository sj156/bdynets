# graphMoDE simulation results

The current study compares original and complete-score Metropolis allocation proposals in Exp-W graphMoDE and graph-free MoDE, using the same synthetic urban population data: 100 sites, 168 observed hours and five generating types.

| Model | Proposal | ARI | Classes | Office split |
|---|---|---:|---:|---|
| Exp-W graphMoDE | Original MH | 0.856 | 10 | 13+7 |
| Exp-W graphMoDE | Complete-score MH | 0.951 | 8 | 20 |
| MoDE | Original MH | 0.877 | 10 | 18+2 |
| MoDE | Complete-score MH | 0.918 | 10 | 19+1 |

**Better representative partitions do not establish convergence.** All improved chains retain fixed allocations after warmup, none recovers five occupied classes in the retained draws, and all registered joint diagnostic criteria fail. The inter-sweep data-dependent design refresh also lacks a single-joint-posterior invariance argument.

[Read the complete study, settings, results and parameter traces](studies/urban-mh-20261211/README.md).

![Original and complete-score MH comparison](studies/urban-mh-20261211/figures/urban-four-fit-comparison.png)

Core functions are maintained in [`bdynets/R`](../bdynets/R) and native routines in [`bdynets/src`](../bdynets/src). This directory holds study configurations, analysis scripts, small results and English figures. It does not contain private provider data or full MCMC payloads.

## Historical studies

The [November 14 eight-method study](README-20261114.md) and its D01/D02 results remain historical evidence. They use a different design and are not relabeled as the current urban experiment. Earlier pilot limitations remain in [KNOWN_ISSUES.md](KNOWN_ISSUES.md).
