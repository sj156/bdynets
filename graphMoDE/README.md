# graphMoDE studies

**Demo data.** Load the [prepared Divvy panel](applications/divvy/input/panel.rds) with `readRDS()` for 100 stations and 744 hourly observations. The urban simulation studies generate synthetic networks. See the [data guide](../data/) for a short R example.

## Chicago bicycle sharing

[Divvy pilot and replication guide](applications/divvy/) · [Station panel](applications/divvy/input/README.md) · [graphMoDE](applications/divvy/tools/divvy-mode.R) · [MoDE](applications/divvy/tools/divvy-competitors.R) · [Comparison](applications/divvy/tools/divvy-compare.R)

The pilot groups 100 stations by hourly departures and evaluates one-hour forecasts on a second week. Both fits use the V5-E-A Gaussian shock. Station assignments varied with initialization, and neither set of chains converged. The two methods gave mixed forecast rankings.

## V5-J on a synthetic road network

[Section 5](studies/urban-v5j-20261225/graphMoDE-v5j-study.pdf) · [Study and settings](studies/urban-v5j-20261225/) · [Four-chain traces](studies/urban-v5j-20261225/traces/README.md) · [Order modes](studies/urban-v5j-20261225/results/joint-modes.csv) · [Sampler diagnostics](studies/urban-v5j-20261225/results/acceptance.csv)

V5-J is the working baseline for the synthetic Exp-W study. The four chains recovered all five groups in every retained draw. The joint order mode (2, 3, 6, 4, 1) occurred 770 times in 8,000 draws. The graph parameters mixed slowly and 635 post-warmup HMC proposals diverged. These limitations preclude reliable inference on the graph parameters. The Divvy pilot above uses its original V5-E-A count model.

## V5-F with class-specific hourly shock variances

[Section 5](studies/urban-v5f-20261224/graphMoDE-v5f-study.pdf) · [Model and results](studies/urban-v5f-20261224/) · [Four-chain traces](studies/urban-v5f-20261224/traces/README.md) · [Joint order modes](studies/urban-v5f-20261224/results/joint-modes.csv)

The V5-F study estimates a separate shock variance for each class. Every retained draw recovered the five generating groups. The pooled order vector (2, 3, 6, 4, 1) occurred in 643 of 8,000 draws. Three chains shared this mode. All five shock variances and three discounts met the diagnostic criteria. Lag orders and graph parameters mixed slowly. This single Exp-W fit leaves the graph's contribution to classification open.

## V5-E-A with a Gaussian state for shared hourly variation

[Section 5](studies/urban-v5ea-20261223/graphMoDE-v5ea-study.pdf) · [Model, settings and results](studies/urban-v5ea-20261223/) · [Four-chain traces](studies/urban-v5ea-20261223/traces/README.md) · [Joint order modes](studies/urban-v5ea-20261223/results/joint-modes.csv)

The standard Poisson log link combines dynamic lag coefficients, three daily harmonics and a shared Gaussian white-noise state. Exp-W estimates both the edge bandwidth and the graph range. The four chains recovered the five generating groups in every retained draw, but their joint order modes differed. The pooled mode (2, 4, 6, 1, 3) occurred in 4.30% of draws. The study reports all 106 diagnostic summaries and the remaining limitations.

## V5-D paired comparison for discussion

[Study and figures](studies/urban-v5d-20261220/) · [Working section](studies/urban-v5d-20261220/graphMoDE-v5d-study.pdf) · [Four-chain supplement](studies/urban-v5d-20261220/traces/README.md) · [Order summaries](studies/urban-v5d-20261220/results/orders.csv)

Both gates recovered all 100 simulated sites with the shared multiplier and daily harmonics. This week shows no gain in classification accuracy from the graph. All 81 shared summaries met the diagnostic criteria in each fit. All 19 graph gate summaries still missed at least one criterion. V5-D remains a candidate extension. The earlier model and its five comparisons follow.

## V0 through IV

[Core functions](../bdynets/R/) · [All ten fits](studies/urban-allocation-20261214/results/comparison.csv) · [40 chain classifications](studies/urban-allocation-20261214/results/chain-partitions.csv) · [Configurations and seeds](studies/urban-allocation-20261214/config/) · [Reproduction](studies/urban-allocation-20261214/REPRODUCE.md)

## Five updates on the same synthetic week

Exp-W and MoDE use the same 100 sites, 24 hours of history and 168 observation hours. Each fit has four chains with 2,000 warmup and 2,000 retained sweeps per chain. ARI compares a pooled representative with the five generating groups. The final columns report rank-normalized split R-hat for log likelihood.

| Update | Exp-W ARI (groups) | MoDE ARI (groups) | Exp-W R-hat | MoDE R-hat | Four chains |
| --- | ---: | ---: | ---: | ---: | --- |
| [V0. Original allocation MH](studies/urban-allocation-20261214/README.md#original-allocation-rule) | 0.8298 (10) | 0.8343 (10) | 1.951 | 3.317 | [Plots](studies/urban-allocation-20261214/figures/v0-traces.png) |
| [I. Original complete score](studies/urban-lagged-20261213/README.md) | 0.9378 (9) | 0.9179 (10) | 3.051 | 3.025 | [Plots](studies/urban-allocation-20261214/figures/v1-traces.png) |
| II. Candidate design, fixed paths | 0.8452 (10) | 0.8109 (10) | 2.299 | 1.943 | [Plots](studies/urban-allocation-20261214/figures/v2-traces.png) |
| III. One label and two paths | 1.0000 (5) | 1.0000 (5) | 1.934 | 2.307 | [Plots](studies/urban-allocation-20261214/figures/v3-traces.png) |
| IV. III plus a group order move | 1.0000 (5) | 1.0000 (5) | 1.242 | 1.071 | [Plots](studies/urban-allocation-20261214/figures/v4-traces.png) |

At the end of warmup, version I had a higher ARI than V0 in all eight matched chains. After warmup, accepted site changes fell from 6 to 0 for Exp-W and from 9 to 8 for MoDE. [Proposal counts](studies/urban-allocation-20261214/results/five-version-movement.csv) · [V0 and I likelihoods](studies/urban-allocation-20261214/figures/v0-likelihood.png) · [All five versions](studies/urban-allocation-20261214/results/five-version-model-comparison.csv)

**None of the ten fits passed the convergence criteria.** In III and IV both models recovered all five groups in every retained draw. In IV, all eight chains also agreed on the order of each group. No order move was accepted after warmup. These results leave uncertainty about the orders unresolved.

![Log likelihood for versions III and IV, centered over the four chains in each panel](studies/urban-allocation-20261214/figures/v4-likelihood.png)

Each panel subtracts one overall mean. The axes use the same scale. [Group-specific traces](studies/urban-allocation-20261214/figures/v4-groups.png) show long intervals without a change in the commuting path for Exp-W and the office path for MoDE.

### Classification maps

Colours indicate generating types. The numbers are the fitted expert identifiers and lag orders. V0 uses the original site proposal with the same lagged design as I.

![V0 pooled classifications for Exp-W and MoDE](studies/urban-allocation-20261214/figures/v0-partitions.png)

![Pooled classifications for versions I to III](studies/urban-allocation-20261214/figures/partitions.png)

![Version IV classifications for Exp-W and MoDE](studies/urban-allocation-20261214/figures/v4-partitions.png)

[Detailed comparison and parameter plots](studies/urban-allocation-20261214/README.md) · [Group diagnostics](studies/urban-allocation-20261214/results/v4-group-diagnostics.csv) · [Order proposals](studies/urban-allocation-20261214/results/v4-order-performance.csv) · [Limitations](KNOWN_ISSUES.md)

## Version I · Original complete-score MH

Keep the [original archive](https://github.com/sj156/bdynets/tree/64ffd67aaf258b76227d2e044dbfb90e2358cce1/graphMoDE/studies/urban-lagged-20261213) and the results below as a separate reference for future comparisons.

The [lagged urban study](studies/urban-lagged-20261213/README.md) compares Exp-W graphMoDE and graph-free MoDE on one synthetic week. The two fits use only past counts in the observation vectors, complete-score non-self Metropolis updates, a path proposal multiplier of 5 and baseline discounts in (0.8, 0.999).

**Both representative partitions keep the 20 office sites together. Neither fit recovers five groups.** The extra groups split individual generating types. No fitted group in either pooled map combines different types.

| Model | Pooled Dahl ARI | Occupied groups | Matched sites | Draws with all offices together | Draws with five groups |
|---|---:|---:|---:|---:|---:|
| Exp-W graphMoDE | 0.9378 | 9 | 95/100 | 6,000/8,000 | 0/8,000 |
| MoDE | 0.9179 | 10 | 93/100 | 4,000/8,000 | 0/8,000 |

![Generating groups and the two pooled Dahl partitions](studies/urban-lagged-20261213/figures/partitions.png)

Each model used four chains of 4,000 sweeps, retaining the last 2,000 per chain. Exp-W accepted 0 of 800,000 site moves after warmup and MoDE accepted 8. No monitored summary passed all convergence criteria. Treat the maps as descriptions of these runs. Section 3.5 establishes detailed balance for the allocation step with a fixed design. Invariance under the design refresh between sweeps remains open.

- [Data, settings, seeds and parameter traces](studies/urban-lagged-20261213/README.md)
- [Pooled results](studies/urban-lagged-20261213/results/comparison.csv) and [chain summaries](studies/urban-lagged-20261213/results/chains.csv)
- [Reproduction instructions](studies/urban-lagged-20261213/REPRODUCE.md) and [R implementation](../bdynets/R/README-urban-mh.md)

## Historical studies

The [December 11 proposal comparison](studies/urban-mh-20261211/README.md) uses the original observation vectors including the current hour. It compares original and complete-score MH for both models. The lagged study reuses the same simulated counts.

The [November 14 eight-method study](studies/section41-eight-20261113/README.md) and its D01/D02 results remain historical evidence. They use a different design and are not relabeled as the current urban experiment. Earlier pilot limitations remain in [KNOWN_ISSUES.md](KNOWN_ISSUES.md).
