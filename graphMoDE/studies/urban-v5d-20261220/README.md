# V5-D on one synthetic traffic week

**Candidate extension for discussion.** The baseline model and the V0 through IV comparisons remain available separately. This comparison uses saved fits for the same 100 sites and 168 observed hours, preceded by 24 hours of history. Each fit has four chains with 2,000 warmup and 2,000 retained sweeps per chain.

[Read the five-page study](graphMoDE-v5d-study.pdf) · [Browse the full trace supplement](traces/README.md) · [Previous comparisons](../urban-allocation-20261214/README.md)

## What the comparison shows

Both fits use a shared group-hour Gamma multiplier and three Fourier harmonics with independent normal priors of mean zero and standard deviation 0.2. Exp-W graphMoDE uses the graph Gaussian processes with bandwidth fixed at 1 km and estimates the range parameter. MoDE uses one vector of global Dirichlet weights. The group memberships match the generating sets in every retained draw for both gates. No site change was accepted after warmup. With all sites observed, this week cannot establish a classification advantage for graphMoDE.

| Retained summary | Exp-W graphMoDE | MoDE |
| --- | ---: | ---: |
| Correct sites | 100/100 | 100/100 |
| Adjusted Rand index | 1 | 1 |
| Draws with any order 9 or 10 | 27/8,000 | 47/8,000 |
| Count log likelihood R-hat | 1.0002 | 1.0007 |
| Shared summaries meeting all criteria | 81/81 | 81/81 |
| Gate summaries meeting all criteria | 0/19 | 17/17 |

![Common membership and order frequencies for the two gates](figures/v5d-classification.png)

The modal orders in both fits are 2 (residential), 3 (office), 6 (commuting), 4 (steady) and 1 (retail and leisure). These are marginal modes. The generator supplies group memberships only. The steady group in MoDE favoured order 1 in chain 4 and order 4 in the other three chains.

We required rank-normalized split R-hat below 1.01 and both bulk and tail ESS of at least 400. The graph gate still mixes slowly. Its HMC step recorded two divergences during warmup and one after warmup in chain 3 at sweep 2,366. The proposal was rejected and the state retained.

![Four chains overlaid for each type in both fits](figures/v5d-orders.png)

## Figures and tables

- [Four-chain traces and diagnostics](traces/README.md) · [Page index](trace-index.csv). The 23 pages include an index and 198 overlays. Each page is available as a separate PDF.
- [Paired summary](results/comparison.csv) · [Site classifications](results/classification.csv). The assigned weight describes the gate alone. A weight is distinct from a posterior membership frequency.
- [Modal orders and means](results/orders.csv) · [All ten order counts by type and chain](results/lag-counts.csv). Chain 0 pools chains 1 to 4. Group numbers follow the type order above.
- [Chain summaries](results/chain-detail.csv) · [Diagnostic values](results/diagnostics.csv). The fixed log bandwidth is recorded for reference and excluded from pass counts and plots.
- [Separate Exp-W comparison with V5-C](results/daily-terms.csv). With the graph specification fixed, the number of draws using order 9 or 10 fell from 7,987 to 27 after adding the daily terms. Each draw counts once.
- [Run settings, source identifiers and seeds](settings.json). The tables and plots use archived fits. No additional sampling was performed for this report.

## Reading the working section

The [section source](graphMoDE-v5d.tex) is identical to Section 5 in the working paper. Build the [standalone wrapper](graphMoDE-v5d-study.tex) with `latexmk -pdf graphMoDE-v5d-study.tex` from this directory. The extract keeps the original page, figure and table numbering. The four source figures show [classification](figures/v5d-classification.pdf), [orders](figures/v5d-orders.pdf), [likelihoods and weights](figures/v5d-mixing.pdf) and [the graph parameters](figures/v5d-graph.pdf).
