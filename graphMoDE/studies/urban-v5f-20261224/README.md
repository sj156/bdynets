# V5-F on a synthetic road network

[Section 5 and references](graphMoDE-v5f-study.pdf) · [Four-chain traces](traces/README.md) · [Joint modes](results/joint-modes.csv) · [Diagnostics](results/diagnostics.csv) · [Run settings](settings.json)

V5-F is the working specification for this study as of 24 December 2026. The Exp-W fit uses one synthetic week, 100 sites, 168 observed hours and 24 hours of lag history. The four chains each retain sweeps 2,001 through 4,000. These results come from the registered fit of 23 December. The diagnostic limitations remain part of the record.

## Model

A Poisson expert combines dynamic coefficients, three deterministic seasonal rotations and a shared Gaussian shock with zero persistence. Its initial intercept is centred at the log of the observed mean. Each class has a time-constant shock variance with an independent inverse-gamma prior of shape 3 and scale 0.02. The prior mean and starting value are both 0.01. The conditional variance update uses 168 shocks per occupied class. The discount applies to the dynamic block alone. The graph Matérn softmax model estimates both the Exp-W edge bandwidth and the range.

## What the chains show

Every retained draw matched all five generating groups by exact membership. The adjusted Rand index was one. No single-site move was accepted after warmup. There were 3,030 accepted order moves in 56,856 eligible proposals. The data generator specifies five activity profiles with one-hour feedback. There is no reference vector of five distinct orders.

| Chain | Residential | Office | Commuting | Steady | Retail and leisure | Modal draws | Share |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 2 | 3 | 6 | 4 | 1 | 241 | 12.05% |
| 2 | 2 | 3 | 6 | 4 | 1 | 132 | 6.60% |
| 3 | 2 | 3 | 6 | 1 | 4 | 130 | 6.50% |
| 4 | 2 | 3 | 6 | 4 | 1 | 152 | 7.60% |
| Pooled | 2 | 3 | 6 | 4 | 1 | 643 | 8.04% |

Each vector records all five orders in the same draw. The pooled vector occurred 118 times in chain 3. It ranks third there. Across chains the 261 observed combinations include 373 draws of the runner-up (2, 4, 6, 1, 3). The marginal modes (2, 3, 6, 1, 1) would assign one order to two groups, which the fitted model excludes.

| Group | Median shock variance | Central 90% interval | Median discount |
| --- | --- | --- | --- |
| Residential | 0.00722 | 0.00581–0.00895 | 0.959 |
| Office | 0.00988 | 0.00806–0.01223 | 0.977 |
| Commuting | 0.00997 | 0.00808–0.01243 | 0.974 |
| Steady | 0.00688 | 0.00557–0.00856 | 0.978 |
| Retail and leisure | 0.00646 | 0.00521–0.00810 | 0.977 |

All five variances and three discounts met the criteria of rank-normalized R-hat below 1.01 and bulk and tail ESS of at least 400. The residential and office discounts had R-hat of 1.0108 and 1.0106. No order or graph parameter passed all checks. Overall, 76 of 111 summaries passed after counting each graph parameter on its log scale only. The joint mode is an empirical summary of these chains. The fit alone cannot establish a classification gain from using a graph.

## Files and conventions

- [Chain summaries](results/chains.csv) give exact matches, mean ARI, draws with five occupied classes, accepted site and order moves, eligible order proposals and Hamiltonian divergences by phase.
- [Synthetic sites](results/sites.csv), [order counts](results/lag-counts.csv) and [all joint vectors](results/joint-vectors.csv) use the fixed group order in the table. Site orders in the site table refer only to the pooled joint mode.
- [Discounts](results/discounts.csv) report fractions below 0.805 and above 0.994. [Diagnostics](results/diagnostics.csv) retain the 113 complete series, including raw and log graph parameters. Group suffixes 1 through 5 follow the table order. The raw and log versions are both plotted.
- [Trace index](trace-index.csv) maps 149 panels to 28 pages. The 36 additional panels show weekly means of higher lag coefficients only when included. Gaps preserve absence. All four chains are overlaid. For a count likelihood with a labelled offset, add the offset back to the vertical axis.
- [Section source](graphMoDE-v5f.tex) and [standalone wrapper](graphMoDE-v5f-study.tex) reproduce the extract with pdfLaTeX. Run latexmk -pdf graphMoDE-v5f-study.tex in this directory. Page numbers follow the working paper. The final page lists references for the extract.
- [Settings](settings.json) identify the development source revision and registration digest. [SHA256SUMS](SHA256SUMS) covers the study files. The shared material includes summaries and rendered plots only. Raw sampler states remain local.
