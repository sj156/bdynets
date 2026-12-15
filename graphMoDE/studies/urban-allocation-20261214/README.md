# How the allocation update affects recovery

**Working comparison · 15 December 2026**
One synthetic city, 100 sites, 168 hours, five generating types. Each model starts with ten occupied experts. The two gates are Exp-W graphMoDE and graph-free MoDE.

[Original complete-score study](../urban-lagged-20261213/README.md) · [Implementation](../../../bdynets/R/README-urban-mh.md) · [Reproduction](REPRODUCE.md) · [All ten fits](results/comparison.csv) · [40 chain partitions](results/chain-partitions.csv)

[All studies](../../README.md) · [V0 results and traces](#original-allocation-rule) · [Version IV results](#whole-group-moves) · [Version IV traces](#version-iv-traces)

## What changed

| Version | Allocation step | Design | Paths at a site move |
| --- | --- | --- | --- |
| [V0](../../../bdynets/R/README-urban-mh.md#v0--original-allocation-rule) | Emission and gate proposal with transition correction | Held for the sweep | Fixed |
| [I](../urban-lagged-20261213/README.md) | Original complete-score MH | Held for the sweep | Fixed |
| [II](../../../bdynets/R/gmde-urban-candidate.R) | Candidate-specific score | Rebuilt for each destination | Fixed |
| [III](../../../bdynets/R/gmde-urban-transport.R) | Joint single-site MH | Rebuilt for each destination | Both affected paths change with the label |
| [IV](../../../bdynets/R/gmde-urban-transport.R) | III followed by one group order proposal | Also rebuilt at the proposed orders | Same site step as III |

Keep version I as an independent reference. Its [pinned source and results](https://github.com/sj156/bdynets/tree/64ffd67aaf258b76227d2e044dbfb90e2358cce1/graphMoDE/studies/urban-lagged-20261213) include the original tables, figures and reproduction code. Its detailed-balance argument conditions on a fixed design within each sweep.

Versions II to IV are subsequent research updates for discussion. They share the candidate-dependent target, matched starts and seeds. Each successive version changes the allocation update. The additional random choices affect subsequent draws. Both gates use lag orders 1 through 10, a proposal multiplier of 5 and Beta(19, 1) discounts truncated to (0.8, 0.999). Initial discounts use (0.9, 0.999). There are four chains per model, with 2,000 warmup and 2,000 retained sweeps each.

## Original allocation rule

We fitted the Section 3.3 rule on 15 December under the conditions of Section 4.6. V0 and I use identical initial states and seeds for each gate and chain. Matching the seeds does not keep later draws synchronized once the proposals differ. V0 uses strictly past counts, a multiplier of 5 and discount support (0.8, 0.999). The earlier December 11 results use other settings.

| Gate | Version | Moves in warmup | Self after warmup | Proposed changes | Rejected changes | Accepted changes |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Exp-W | V0 | 293 | 705,184 | 94,816 | 94,810 | 6 |
| Exp-W | I | 847 | 0 | 800,000 | 800,000 | 0 |
| MoDE | V0 | 311 | 692,680 | 107,320 | 107,311 | 9 |
| MoDE | I | 813 | 0 | 800,000 | 799,992 | 8 |

The last four columns cover 800,000 retained site visits per fit. The `proposed` column in the comparison CSV counts only proposals to change labels. At sweep 2,000, all eight version I chains had higher ARI than their V0 counterparts. V0 kept all ten experts occupied in every retained draw. The two pooled V0 partitions split 230 and 226 same-type pairs and mixed 8 and 6 different-type pairs for Exp-W and MoDE, respectively. Version I reduced splitting and eliminated mixing in these representatives. This change did not increase movement after warmup.

[Initial states and seeds](provenance/five-version-pairing.csv) · [Movements by phase](results/five-version-movement.csv) · [All ten fits](results/five-version-model-comparison.csv) · [All forty chains](results/five-version-chain-comparison.csv) · [Type counts by expert](results/five-version-groups.csv)

![Four chains for V0 under each gate. Shading shows warmup. The last row shows the centered retained log likelihood.](figures/v0-traces.png)

![V0 and I likelihoods after subtracting one four-chain mean per panel, with common axes](figures/v0-likelihood.png)

[Exp-W sites](results/v0-graph-sites.csv) · [MoDE sites](results/v0-mode-sites.csv) · [Exp-W diagnostics](results/v0-graph-diagnostics.csv) · [MoDE diagnostics](results/v0-mode-diagnostics.csv)

[Exp-W scalars](figures/v0-graph-parameters.pdf) · [MoDE scalars](figures/v0-mode-parameters.pdf) · [Exp-W coefficients](figures/v0-graph-dynamic-coefficients.pdf) · [MoDE coefficients](figures/v0-mode-dynamic-coefficients.pdf) · [Exp-W fields](figures/v0-graph-spatial-field.pdf)

## Classifications

| Version | Gate | Pooled Dahl ARI | Groups | Matched sites | Office group sizes | Exact draws |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| V0 | Exp-W | 0.8298 | 10 | 87 | 18 + 1 + 1 | 0/8,000 |
| V0 | MoDE | 0.8343 | 10 | 87 | 19 + 1 | 0/8,000 |
| I | Exp-W | 0.9378 | 9 | 95 | 20 | 0/8,000 |
| I | MoDE | 0.9179 | 10 | 93 | 20 | 0/8,000 |
| II | Exp-W | 0.8452 | 10 | 84 | 18 + 1 + 1 | 0/8,000 |
| II | MoDE | 0.8109 | 10 | 79 | 18 + 1 + 1 | 0/8,000 |
| III | Exp-W | 1.0000 | 5 | 100 | 20 | 8,000/8,000 |
| III | MoDE | 1.0000 | 5 | 100 | 20 | 8,000/8,000 |
| IV | Exp-W | 1.0000 | 5 | 100 | 20 | 8,000/8,000 |
| IV | MoDE | 1.0000 | 5 | 100 | 20 | 8,000/8,000 |

![V0 assignments by site](figures/v0-partitions.png)

![Colour gives generating type. Numbers give fitted lag order.](figures/partitions.png)

![Version IV assignments by site](figures/v4-partitions.png)

The site maps use the actual expert numbers. Each number also selects the lag order. Exact recovery counts matching partitions up to label permutation. In version III the residential sites stay together but occupy expert 9 or 10 depending on the chain. See the [warmup history and representative orders](results/warmup-events.csv). The order in that table is residential, office, commuting, steady and retail.

![Pairwise co-membership across four chains, ordered by generating type and site](figures/co-membership.png)

## Whole-group moves

Version IV keeps the site transition in III. It then proposes one unordered pair of experts per sweep. Half the mass is uniform on adjacent pairs and half on all 45 pairs. The group, its discount and its gate move together. The standardized path remains with the expert. [Implementation and acceptance rule](../../../bdynets/R/README-urban-mh.md#version-iv--whole-group-order-mh).

| Gate | Warmup accepted / attempted | Retained relocation | Retained swap | Retained total | Both empty after warmup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exp-W | 91 / 5,425 | 0 / 2,752 | 0 / 2,652 | 0 / 5,404 | 2,596 |
| MoDE | 76 / 5,370 | 0 / 2,724 | 0 / 2,663 | 0 / 5,387 | 2,613 |

The denominators exclude draws of two empty experts. All eight chains stayed at orders 8, 7, 9, 6 and 10 for residential, office, commuting, steady and retail sites throughout the retained period. These are the five largest available orders. The synthetic types define a partition but supply no generating lag orders. Zero accepted moves alone cannot distinguish posterior concentration from limited exploration.

[Move counts](results/v4-order-performance.csv) · [Exp-W assignments](results/v4-graph-sites.csv) · [MoDE assignments](results/v4-mode-sites.csv) · [Checks of the likelihood and MH identities](results/v4-validation.csv)

## Mixing

| Version | Gate | Moves per 800,000 visits | Path acceptance | Log likelihood R-hat | Bulk ESS | Tail ESS | Checks passed |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| V0 | Exp-W | 6 | 22.22% | 1.951 | 6.02 | 13.79 | 0/29 |
| V0 | MoDE | 9 | 20.16% | 3.317 | 4.44 | 10.86 | 0/36 |
| I | Exp-W | 0 | 27.87% | 3.051 | 4.54 | 14.63 | 0/29 |
| I | MoDE | 8 | 29.66% | 3.025 | 4.53 | 11.83 | 0/36 |
| II | Exp-W | 0 | 17.81% | 2.299 | 4.98 | 11.01 | 0/29 |
| II | MoDE | 1 | 17.78% | 1.943 | 5.54 | 24.58 | 1/36 |
| III | Exp-W | 0 | 7.81% | 1.934 | 5.57 | 37.42 | 2/29 |
| III | MoDE | 0 | 9.29% | 2.307 | 5.07 | 22.53 | 6/36 |
| IV | Exp-W | 0 | 10.76% | 1.242 | 12.24 | 44.04 | 5/29 |
| IV | MoDE | 0 | 10.45% | 1.071 | 41.78 | 43.46 | 16/36 |

Path acceptance covers the separate occupied-expert update after warmup. The thresholds are rank-normalized split R-hat below 1.01 and bulk and tail ESS of at least 400. A constant series cannot pass all three checks. See chain summaries for [II and III](results/paired-chains.csv) and [III and IV](results/v4-chain-comparison.csv).

**No fit passed the convergence checks.** In version III every chain reached the generating partition during warmup, then accepted no further site moves. Stable partitions coexist with different lag orders and separated continuous traces. These dependent draws on one synthetic week cannot establish posterior concentration, performance on new data or a ranking of the gates.

## Version IV traces

![Versions III and IV, centered likelihoods](figures/v4-likelihood.png)

The range of the four mean log likelihoods fell from 132.06 to 39.01 for Exp-W and from 240.99 to 14.00 for MoDE. Each panel subtracts a single overall mean. The curves share the vertical scale. [Model comparison](results/v4-model-comparison.csv).

![ARI, occupied count, discount for expert 7 and centered log likelihood](figures/v4-traces.png)

The shaded region marks warmup. In IV expert 7 contains the office group in every retained draw, and expert 2 is empty. Across occupied experts 98.74% of retained discounts for Exp-W and 98.60% for MoDE fell below 0.805. Neither gate had an occupied-expert discount that passed all three checks.

![Retained log likelihood by generating group](figures/v4-groups.png)

The group panels are centered separately and use different vertical scales. The commuting path in Exp-W chain 2 remained unchanged for 1,361 consecutive sweeps. The office path in MoDE chain 4 remained unchanged for 570. Their group log-likelihood bulk ESS values were 9.87 and 10.33. The corresponding tail ESS estimates are unavailable.

[Group diagnostics](results/v4-group-diagnostics.csv) · [Group summaries by chain](results/v4-group-chains.csv) · [Group traces](results/v4-group-traces.csv.gz) · [Exp-W scalars](figures/v4-graph-parameters.pdf) · [MoDE scalars](figures/v4-mode-parameters.pdf) · [Exp-W coefficients](figures/v4-graph-dynamic-coefficients.pdf) · [MoDE coefficients](figures/v4-mode-dynamic-coefficients.pdf) · [Spatial fields](figures/v4-graph-spatial-field.pdf)

## Trace plots

In versions I to III below, the first two rows follow ARI and group count. The third enlarges the log likelihood after warmup. The last shows the discount for expert 2. Each line is one chain. Original expert numbers are retained. Empty experts receive prior draws. The full parameter files cover all ten experts, including the dynamic coefficients at hours 1, 84 and 168 and spatial fields at five sites.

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
