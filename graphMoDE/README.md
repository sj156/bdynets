# graphMoDE simulation results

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

The [November 14 eight-method study](README-20261114.md) and its D01/D02 results remain historical evidence. They use a different design and are not relabeled as the current urban experiment. Earlier pilot limitations remain in [KNOWN_ISSUES.md](KNOWN_ISSUES.md).
