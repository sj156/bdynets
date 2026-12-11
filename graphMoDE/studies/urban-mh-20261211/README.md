# Urban population: original and complete-score MH

This study compares two allocation proposals in Exp-W graphMoDE and graph-free MoDE on **the same original synthetic dataset**. Four fits each use four chains of 4,000 sweeps, discarding the first 2,000. The complete-score proposal improves the representative partition, but the retained allocations do not mix and five occupied classes are not recovered.

| Model | Allocation proposal | Pooled Dahl ARI | Occupied classes | Office split | Matched sites |
|---|---|---:|---:|---|---:|
| Exp-W graphMoDE | Original MH | 0.856 | 10 | 13+7 | 87 |
| Exp-W graphMoDE | Complete-score, non-self MH | 0.951 | 8 | 20 | 96 |
| MoDE (no graph) | Original MH | 0.877 | 10 | 18+2 | 90 |
| MoDE (no graph) | Complete-score, non-self MH | 0.918 | 10 | 19+1 | 93 |

![Generating groups and four fitted partitions](figures/urban-four-fit-comparison.png)

Dahl's criterion uses pooled pairwise co-membership frequencies, not generating labels. The five principal colors are matched to the generating types for display only. Additional colors denote additional fitted components. No groups were manually merged.

## Data and settings

A synthetic 10 km by 10 km city has 100 one-kilometer analysis cells, each containing 100 fine cells of width 100 meters. Its 172 bidirectional road segments include two bridges. Five activity types each contain 20 sites: residential, office, commuting, steady, and retail/leisure. Counts cover 168 observed hours after 48 initialization hours; the last 24 initialization hours supply lagged history. The daily baseline mean is 42; persistence is 0.65; log-innovation standard deviation is 0.085; normalized within-cell lognormal weights use log standard deviation 0.9. No provider data, private traffic data or OSM inputs are used.

The generator and all four seeds are in [the data configuration](config/data-generation.json) and [the core generator](../../../bdynets/R/gmde-urban-population.R). Aggregate counts, history and roads are in `data/`; generating labels and curves are in `truth/` and are reserved for evaluation. The road network and population profiles are available as [road PDF](figures/urban-population-road-network.pdf) and [time-series PDF](figures/urban-population-hourly-profiles.pdf).

Each fit uses K=10 components, initialized by sorting the first observed counts into ten blocks of ten (site ID breaks ties). The design for component k has an intercept plus log(1 + class mean count) at the current time and k-1 lags. Designs are computed from incoming allocations at each sweep and held fixed throughout that sweep. Empty classes have zero slope entries at the next refresh. The initial-state mean is (log of the observed overall mean, 0, ...), with covariance diag(1, 0.5, ...). Discounts have Beta(19,1) priors truncated to (0.9,0.999) and logit random-walk standard deviation 0.15. Other fixed settings are c=log(2), rho=1 and full 168-time-point state-path blocks. Exp-W uses nu=3, tau=1 and the existing bandwidth/range priors. MoDE retains Dirichlet(0.1,...,0.1) in **both** runs; no new sparsity prior is added.

[The four configurations](config/) record initialization and sampling seeds. The improved fits regenerate their corresponding original initial states; they do not resume old checkpoints. The models, data and other parameter updates are unchanged. The allocation proposal and its acceptance correction are described in [ALGORITHM.md](ALGORITHM.md).

## Results and limitations

[Main results](results/comparison.csv), [per-chain results](results/chain-comparison.csv), [fragmentation by type](results/type-splits.csv), and [office-chain summaries](results/office-chains.csv) accompany the figure. Per-method directories include site-level partitions, diagnostics and compressed scalar trace tables.

The improved Exp-W partition recovers all 20 office, residential and commuting sites in their respective single groups. Its remaining splits are steady 18+2 and retail/leisure 18+1+1. The improved MoDE office split remains 19+1. Chain-specific ARIs are:

| Fit | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|---|---:|---:|---:|---:|
| Original Exp-W | 0.856 | 0.768 | 0.779 | 0.759 |
| Complete-score Exp-W | 0.917 | 0.951 | 0.910 | 0.900 |
| Original MoDE | 0.877 | 0.739 | 0.811 | 0.748 |
| Complete-score MoDE | 0.891 | 0.918 | 0.631 | 0.851 |

**Convergence is not established.** Every improved chain has zero accepted allocation changes in its retained 2,000 sweeps. No retained draw in any of the four fits has exactly five occupied classes. None of the 29 monitored Exp-W or 36 monitored MoDE summaries passes all registered checks (rank-normalized split R-hat < 1.01, bulk and tail ESS >= 400). The improved observation-log-likelihood R-hat values are 2.496 and 2.986. Continuous parameters still move when allocations are fixed. In particular, the improved MoDE third chain is substantially worse than its peers. This is one synthetic realization, not a repeated-dataset performance study. No forecast scores or results for the other six planned comparison models are claimed.

![Allocation summaries across all chains](figures/allocation-traces.png)

## Parameter trace plots

The following plots use saved draws from the **two complete-score fits**. Scalars include all 4,000 sweeps; theta and phi include only saved iterations 2,001-4,000. Component labels are retained without alignment. Empty components continue to receive prior parameter updates, so a dense trace band does not demonstrate allocation mixing.

![Exp-W scalar parameters](figures/graph-parameters-overview.png)

![MoDE scalar parameters](figures/mode-parameters-overview.png)

- [All scalar traces: four-page PDF](figures/scalar-parameters.pdf): h, kappa, their log scales, ten Exp-W discounts, ten MoDE discounts and ten MoDE weights.
- [Exp-W theta: 30-page PDF](figures/graph-dynamic-coefficients.pdf) and [MoDE theta: 30-page PDF](figures/mode-dynamic-coefficients.pdf): every coefficient of all ten components at observed times 1, 84 and 168 (195 selected coordinates per model). Stored paths include time zero, so time t uses row t+1.
- [Exp-W phi: ten-page PDF](figures/graph-spatial-field.pdf): all ten components at sites 1, 10, 45, 91 and 100. These are the four corners plus the site closest to (5,5), with the smallest site ID breaking ties.
- [Selected sites](results/selected-spatial-sites.csv) and [component occupancy by chain](results/slot-occupancy.csv) document the selections and empty components.

These fixed times and sites were selected before inspecting their traces. Full chain payloads and the selected-draw cache remain external; the repository supplies rendered selected-parameter traces, not every posterior draw. The plot module can re-extract these figures when those saved chain blocks are available.

## Reproduction

Core functions are in [`bdynets/R`](../../../bdynets/R); the optimized transition-density routine is in [`bdynets/src`](../../../bdynets/src). The study scripts call those functions rather than redefine them. No library is installed or updated by the scripts. R 4.4.0 produced the recorded runs; required packages include Rcpp, BayesLogit, jsonlite and digest. Figure scripts additionally use ragg and clue. See [REPRODUCE.md](REPRODUCE.md) for explicit build, check, registration and run commands. Sourcing modules or reading results never launches a chain.

[Provenance](provenance/) records original source identities, input hashes and deterministic checks. The original checks covered 80 transition-density cases, 270 ordered-pair detailed-balance cases and four deterministic sequential scans. Publication adds a source-build and registered-symbol check without new MCMC. The conditional MH proof holds for a fixed design. Recomputing the design from allocations between sweeps has not been shown to preserve a single joint posterior with candidate-specific designs.
