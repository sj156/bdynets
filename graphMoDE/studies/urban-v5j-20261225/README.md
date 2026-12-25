# V5-J on a synthetic road network

[Section 5](graphMoDE-v5j-study.pdf) · [Four-chain traces](traces/README.md) · [Joint order modes](results/joint-modes.csv) · [Diagnostics](results/diagnostics.csv) · [Settings](settings.json)

V5-J is the working baseline for the synthetic Exp-W study as of 25 December 2026. The study covers 100 sites, 24 hours of lag history and 168 observed hours. Four chains ran for 4,000 sweeps each. The results include all 8,000 draws from sweeps 2,001–4,000. The [Chicago Divvy pilot](../../applications/divvy/) used a separate sampler with the V5-E-A count model.

## Model and computation

The Poisson experts have dynamic intercepts and lag coefficients, three deterministic daily rotations and an independent hourly Gaussian shock shared within each class. Each class has a constant shock variance with an inverse-gamma prior of shape 3 and scale 0.02. Only the dynamic block receives the discount. The graph gate estimates the bandwidth and the range.

Table 4 gives the equations for all ten updates. The sampler makes one Gaussian marginal order proposal per sweep. A marginal Metropolis update for each occupied discount precedes the seasonal draw and information-form forward filtering and backward sampling. The graph update uses noncentered joint Hamiltonian Monte Carlo (HMC) with a fixed mass matrix. The warmup target is 0.40.

## Results and limitations

Every retained draw matched the five generating groups of 20 sites each. No site moved after warmup. Whole-group moves changed orders without changing membership. Of 8,000 order proposals, 2,270 involved two empty experts. The sampler accepted 1,401 of 5,730 eligible proposals (24.45%) and 37,424 of 40,000 occupied discount proposals (93.56%).

| Chain | Residential | Office | Commuting | Steady | Retail and leisure | Modal count | Share |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 2 | 3 | 6 | 4 | 1 | 261 | 13.05% |
| 2 | 2 | 3 | 6 | 4 | 1 | 203 | 10.15% |
| 3 | 2 | 4 | 6 | 1 | 3 | 103 | 5.15% |
| 4 | 2 | 4 | 6 | 3 | 1 | 207 | 10.35% |
| Pooled | 2 | 3 | 6 | 4 | 1 | 770 | 9.63% |

The pooled vector ranked second in chains 3 and 4 with 102 and 204 draws. The generator supplies five activity profiles with one-hour feedback. It does not specify five distinct true lag orders.

The joint graph update accepted 3,809 of 8,000 post-warmup proposals (47.61%). The chains recorded 359 divergences during warmup and 635 afterwards. Post-warmup counts by chain were 176, 201, 165 and 93. Bandwidth and range had R-hat values of 1.1242 and 1.1779 and bulk effective sample sizes of 25 and 16. The fit does not support precise inference on these parameters or isolate the graph's contribution to classification.

## Reading the files

- [Chain summaries](results/chains.csv) and [acceptance counts](results/acceptance.csv) report the phase and proposal denominators. The [site table](results/sites.csv) uses orders from the pooled joint mode.
- [Lag counts](results/lag-counts.csv) and [all 190 joint vectors](results/joint-vectors.csv) follow the membership order in the table. [Discounts and shock variances](results/discounts.csv) summarize the occupied classes.
- [Diagnostics](results/diagnostics.csv) contain 113 complete series. Counting each graph parameter on the log scale only leaves 111 summaries. Of these, 73 had rank-normalized split R-hat below 1.01 and bulk and tail ESS of at least 400. All five shock variances met these criteria. None of the five lag orders, five discounts or two graph parameters did.
- The [trace index](trace-index.csv) maps 143 panels to 28 pages. The 30 conditional higher-lag panels show weekly means only where the lag is included. A blank interval indicates absence. The final linear predictor series excludes the hourly shock. For count likelihoods, add the labelled offset back to the plotted values.
- The [source](graphMoDE-v5j.tex) and [wrapper](graphMoDE-v5j-study.tex) reproduce the extract with `latexmk -pdf graphMoDE-v5j-study.tex`. The wrapper retains external equation and section numbers from the full working paper. The [settings](settings.json) identify the development revision and registration. The [checksums](SHA256SUMS) cover the study files. Raw chains remain local.
