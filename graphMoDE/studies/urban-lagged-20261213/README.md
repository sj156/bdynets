# Lagged urban population study

This study uses the same synthetic week as the [December 11 experiment](../urban-mh-20261211/README.md). It compares Exp-W graphMoDE with graph-free MoDE under the working specification in Sections 3.5 and 4. The results come from eight completed chains in the December 12 discount experiment. This archive uses only the fits with lower bound 0.8.

**Both pooled Dahl partitions preserve all 20 office sites in one group.** The extra groups split other types. Neither model visits five occupied groups in any of its 8,000 retained draws.

| Model | ARI | Groups | Matched sites | Split pairs | Mixed pairs | Selected chain and sweep |
|---|---:|---:|---:|---:|---:|---|
| Exp-W | 0.9378 | 9 | 95/100 | 92 | 0 | 1, 2001 |
| MoDE | 0.9179 | 10 | 93/100 | 120 | 0 | 3, 2618 |

![True groups and fitted partitions on the same grid](figures/partitions.png)

| Generating type | Exp-W subgroup sizes | MoDE subgroup sizes |
|---|---|---|
| Residential | 20 | 19 + 1 |
| Office | 20 | 20 |
| Commuting | 19 + 1 | 19 + 1 |
| Steady | 18 + 2 | 15 + 3 + 1 + 1 |
| Retail / leisure | 18 + 1 + 1 | 20 |

Dahl's criterion selects a retained partition closest to the pooled co-membership matrix in squared Frobenius distance. ARI is the adjusted Rand index against the five generating types. One-to-one maximum overlap gives the matched site count. A split pair shares only its true type. A mixed pair shares only its fitted group. The map labels are local to each fit. Colours do not merge groups.

[Comparison table](results/comparison.csv) · [Chain-level results](results/chains.csv) · [Exp-W labels](results/graph/sites.csv) · [MoDE labels](results/mode/sites.csv)

## Data and fitting protocol

The [synthetic counts](data/Y.csv) span 100 sites on a 10 by 10 grid and 168 consecutive hours. The [24-hour history](data/prehistory.csv) provides the early lags. The [road network](figures/urban-population-road-network.pdf) has 172 edges including two bridges. Each of the [five hourly profiles](figures/urban-population-hourly-profiles.pdf) generates 20 series. Only Exp-W uses roads. Both fits start from ten equal groups ranked by the first count, with site identifier breaking ties. The [generating labels](truth/groups.csv) enter evaluation and display only.

At the start of a sweep, the incoming labels determine group sizes and totals. Expert $k$ has the observation vector

$$
F_{k,t}=\left(1,\log\left(1+\frac{S_{k,t-1}}{N_k}\right),\ldots,\log\left(1+\frac{S_{k,t-k}}{N_k}\right)\right)^\top.
$$

An empty group has zero entries after the intercept. All vectors remain fixed within the sweep. For each site, the [complete-score MH update](../../../bdynets/R/gmde-urban-fullscore.R) combines the observation likelihood and membership probability with the transition-density changes in the source and destination groups. It proposes a different label and corrects for the forward and reverse proposal probabilities. Accepted moves update group summaries immediately. The next sweep refreshes the observation vectors. The fixed-design argument alone does not establish a joint posterior invariant under this refresh.

- Both fits use $K=10$, $c=\log 2$, $\rho=5$ and one 168-hour state-path proposal per occupied expert and sweep. The prior on $d_k$ is Beta(19, 1) truncated to $(0.8, 0.999)$. Only initialization uses $(0.9, 0.999)$. The logit proposal standard deviation is 0.15.
- [Exp-W configuration and seeds](config/graph.json) specify spatial membership probabilities, $\nu=3$, $\tau=1$ and four initial bandwidths. [MoDE configuration and seeds](config/mode.json) specify one global Dirichlet weight vector with concentration 0.1 per component. Neither fit adds another sparsity factor or merges groups after sampling.
- The [preliminary proposal comparison](provenance/rho-ranking.csv) used a discount lower bound of 0.9. Among 1, 5 and 10, the geometric mean across models of squared log-intensity movement per chain-minute was highest at 5, only 1.37% above 10. This local tuning criterion used no generating labels.
- Each model ran four fresh chains of 4,000 sweeps with 2,000 discarded per chain. The comparison concerns one synthetic week. It does not assess predictive performance.

## Sampling limitations

| Post-warmup measure | Exp-W | MoDE |
|---|---:|---:|
| Accepted site moves | 0 / 800,000 | 8 / 800,000 |
| Accepted state-path proposals | 27.87% | 29.66% |
| All office sites together | 6,000 / 8,000 | 4,000 / 8,000 |
| Draws with five groups | 0 / 8,000 | 0 / 8,000 |
| Discounts below 0.805 for groups of at least 11 sites | 38,934 / 40,000 | 36,868 / 40,000 |
| Log-likelihood split R-hat | 3.051 | 3.025 |
| Log-likelihood bulk ESS | 4.54 | 4.53 |
| Monitored summaries passing all checks | 0 / 29 | 0 / 36 |

All eight MoDE moves occurred in chain 3 and involved steady sites. No office site changed group after warmup. The checks require rank-normalized split R-hat below 1.01 and bulk and tail ESS of at least 400. The chains do not establish convergence. The pooled maps describe these particular runs.

[Exp-W diagnostics](results/graph/diagnostics.csv) · [MoDE diagnostics](results/mode/diagnostics.csv) · [Discount boundary summaries](results/boundary.csv) · [Component sizes](results/slot-occupancy.csv)

## Parameter traces

[All scalar parameters](figures/scalar-parameters.pdf) cover sweeps 1–4,000. The [Exp-W overview](figures/graph-parameters-overview.png) and [MoDE overview](figures/mode-parameters-overview.png) mark the end of warmup. The following plots use the saved draws at sweeps 2,001–4,000, with original expert identifiers and no smoothing.

| Parameter | Selection | Paper panel | All ten experts |
|---|---|---|---|
| Exp-W dynamic coefficients | Hours 1, 84 and 168 | [Expert 1](figures/graph-theta-k1-preview.pdf) | [All coefficients](figures/graph-dynamic-coefficients.pdf) |
| MoDE dynamic coefficients | Hours 1, 84 and 168 | [Expert 1](figures/mode-theta-k1-preview.pdf) | [All coefficients](figures/mode-dynamic-coefficients.pdf) |
| Exp-W membership field | Four corners and central site 45 | [Expert 1](figures/graph-spatial-k1-preview.pdf) | [All fields](figures/graph-spatial-field.pdf) |

The [selected sites](results/selected-spatial-sites.csv) are 1, 10, 45, 91 and 100. The smallest identifier resolves the tie at the centre. Since each expert has its own lag order, the same index fixes the dimension across chains. Its membership can vary.

[Reproduction instructions](REPRODUCE.md) · [R implementation](../../../bdynets/R/README-urban-mh.md) · [Run provenance](provenance/source.json) · [Checksums](SHA256SUMS)
