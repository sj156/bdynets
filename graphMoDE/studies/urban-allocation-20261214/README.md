# How the allocation update affects recovery

**Working comparison · 14 December 2026**  
One synthetic city, 100 sites, 168 hours, five generating types. Each model starts with ten occupied experts. The two gates are Exp-W graphMoDE and graph-free MoDE.

[Original complete-score study](../urban-lagged-20261213/README.md) · [Implementation](../../../bdynets/R/urban-allocation/README.md) · [Reproduction](REPRODUCE.md) · [All six fits](results/comparison.csv) · [24 chain partitions](results/chain-partitions.csv)

## What changed

| Version | Allocation step | Design | Paths at a site move |
| --- | --- | --- | --- |
| [I](../urban-lagged-20261213/README.md) | Original complete-score MH | Held for the sweep | Fixed |
| [II](../../../bdynets/R/urban-allocation/gmde-urban-fullscore.R) | Candidate-specific score | Rebuilt for each destination | Fixed |
| [III](../../../bdynets/R/urban-allocation/gmde-urban-transport.R) | Joint single-site MH | Rebuilt for each destination | Both affected paths change with the label |

Keep version I as an independent reference. Its [pinned source and results](https://github.com/sj156/bdynets/tree/64ffd67aaf258b76227d2e044dbfb90e2358cce1/graphMoDE/studies/urban-lagged-20261213) include the original tables, figures and reproduction code. Its detailed-balance argument conditions on a fixed design within each sweep.

Versions II and III are subsequent research updates for discussion. They share the candidate-dependent target, matched starts and seeds. Only the allocation step changes between these two runs. Both gates use lag orders 1 through 10, a proposal multiplier of 5 and Beta(19, 1) discounts truncated to (0.8, 0.999). Initial discounts use (0.9, 0.999). There are four chains per model, with 2,000 warmup and 2,000 retained sweeps each.

## Classifications

| Version | Gate | Pooled Dahl ARI | Groups | Matched sites | Office group sizes | Exact draws |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| I | Exp-W | 0.9378 | 9 | 95 | 20 | 0/8,000 |
| I | MoDE | 0.9179 | 10 | 93 | 20 | 0/8,000 |
| II | Exp-W | 0.8452 | 10 | 84 | 18 + 1 + 1 | 0/8,000 |
| II | MoDE | 0.8109 | 10 | 79 | 18 + 1 + 1 | 0/8,000 |
| III | Exp-W | 1.0000 | 5 | 100 | 20 | 8,000/8,000 |
| III | MoDE | 1.0000 | 5 | 100 | 20 | 8,000/8,000 |

![Colour gives generating type. Numbers give fitted lag order.](figures/partitions.png)

The site maps use the actual expert numbers. Each number also selects the lag order. Exact recovery counts matching partitions up to label permutation. In version III the residential sites stay together but occupy expert 9 or 10 depending on the chain. See the [warmup history and representative orders](results/warmup-events.csv). The order in that table is residential, office, commuting, steady and retail.

![Pairwise co-membership across four chains, ordered by generating type and site](figures/co-membership.png)

## Mixing

| Version | Gate | Site moves accepted out of 800,000 | Path acceptance | Log likelihood R-hat | Bulk ESS | Tail ESS | Checks passed |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| I | Exp-W | 0 | 27.87% | 3.051 | 4.54 | 14.63 | 0/29 |
| I | MoDE | 8 | 29.66% | 3.025 | 4.53 | 11.83 | 0/36 |
| II | Exp-W | 0 | 17.81% | 2.299 | 4.98 | 11.01 | 0/29 |
| II | MoDE | 1 | 17.78% | 1.943 | 5.54 | 24.58 | 1/36 |
| III | Exp-W | 0 | 7.81% | 1.934 | 5.57 | 37.42 | 2/29 |
| III | MoDE | 0 | 9.29% | 2.307 | 5.07 | 22.53 | 6/36 |

Path acceptance covers the separate occupied-expert update after warmup. The thresholds are rank-normalized split R-hat below 1.01 and bulk and tail ESS of at least 400. A constant series cannot pass all three checks. The [paired chain summaries](results/paired-chains.csv) include elapsed time and path acceptance.

**No fit passed the convergence checks.** In version III every chain reached the generating partition during warmup, then accepted no further site moves. Stable partitions coexist with different lag orders and separated continuous traces. These dependent draws on one synthetic week cannot establish posterior concentration, performance on new data or a ranking of the gates.

## Trace plots

The first two rows follow ARI and group count. The third enlarges the log likelihood after warmup. The last shows the discount for expert 2. Each line is one chain. Original expert numbers are retained. Empty experts receive prior draws. The full parameter files cover all ten experts, including the dynamic coefficients at hours 1, 84 and 168 and spatial fields at five sites.

### I. Original complete-score MH

[Original classification](../urban-lagged-20261213/figures/partitions.png) · [Scalars](../urban-lagged-20261213/figures/scalar-parameters.pdf) · [Exp-W coefficients](../urban-lagged-20261213/figures/graph-dynamic-coefficients.pdf) · [MoDE coefficients](../urban-lagged-20261213/figures/mode-dynamic-coefficients.pdf) · [Spatial fields](../urban-lagged-20261213/figures/graph-spatial-field.pdf)

![Four chains under version I](figures/v1-traces.png)

### II. Candidate designs and fixed paths

[Exp-W scalars](figures/v2/graph-parameters.pdf) · [MoDE scalars](figures/v2/mode-parameters.pdf) · [Exp-W coefficients](figures/v2/graph-dynamic-coefficients.pdf) · [MoDE coefficients](figures/v2/mode-dynamic-coefficients.pdf) · [Spatial fields](figures/v2/graph-spatial-field.pdf)

![Four chains under version II](figures/v2-traces.png)

### III. Joint label and path update

[Exp-W scalars](figures/v3/graph-parameters.pdf) · [MoDE scalars](figures/v3/mode-parameters.pdf) · [Exp-W coefficients](figures/v3/graph-dynamic-coefficients.pdf) · [MoDE coefficients](figures/v3/mode-dynamic-coefficients.pdf) · [Spatial fields](figures/v3/graph-spatial-field.pdf)

![Four chains under version III](figures/v3-traces.png)

[Configurations and seeds](config/) · [Versioned site tables and saved scalar traces](results/) · [Source identities](provenance/runs.csv) · [Checksums](SHA256SUMS)
