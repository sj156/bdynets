# V5-E-A on a synthetic road network

[Section 5 and references](graphMoDE-v5ea-study.pdf) · [Four-chain traces](traces/README.md) · [Diagnostic values](results/diagnostics.csv)

This study fits one Exp-W graphMoDE model to 100 synthetic sites observed for 168 hours after 24 hours of recorded history. The generator assigns five activity profiles. It supplies no target vector of five distinct lag orders.

## Model

An independent Gaussian shock shared within each group and hour has transition zero and innovation variance 0.01. The seasonal block has three deterministic rotations with independent initial Gaussian coordinates of standard deviation 0.2. Discounting applies only to the dynamic intercept and lag coefficients. The Poisson predictor uses the standard log link. The intercept prior mean is the log observed mean minus 0.005, with the same shift applied to the starting paths. The graph Matérn softmax gate learns both the exponential edge bandwidth and the range.

## What the retained draws show

All four chains recovered the same five generating groups in every retained draw. No single-site changes were accepted after warmup. Whole groups changed orders in 3,179 of 57,297 eligible proposals. The pooled joint mode was (2, 4, 6, 1, 3) in 344 of 8,000 draws. The four chain-specific modes differed.

All five baseline discounts met the diagnostic criteria. Each of the five order series and both graph parameters missed at least one criterion. Across 106 summaries, 76 passed. Two Hamiltonian divergences occurred during warmup and one occurred after warmup in chain 4. This single fit cannot quantify a classification gain from the graph.

## Reading the tables

- [Joint modes](results/joint-modes.csv) and [counts of distinct combinations](results/joint-checks.csv). Chain 0 pools all four chains. The type order is residential, office, commuting, steady, and retail and leisure.
- [Marginal order frequencies](results/lag-counts.csv). Single-group modes may repeat even though every joint draw has distinct orders.
- [Site summaries](results/sites.csv). The assigned probability is a softmax gate weight. Classification also uses the count data.
- [Chain summaries](results/chain-detail.csv) and [Hamiltonian diagnostics](results/hmc-summary.csv). The columns u and v denote log range and log bandwidth.
- [All 106 diagnostic summaries](results/diagnostics.csv) and [trace index](trace-index.csv). Passing requires R-hat below 1.01 and both bulk and tail ESS of at least 400. The intercept and signal use the standard coordinates throughout.
- [Settings, seeds and source identifiers](settings.json). The source commit identifies the registered development snapshot. The archive contains aggregate outputs. The sampler was not rerun for this publication.

## Section source

The [section text](graphMoDE-v5ea.tex) and two figures match pages 33–38 of the working draft. The [standalone wrapper](graphMoDE-v5ea-study.tex) adds the two cited references on the last page. Compile it with `latexmk -pdf graphMoDE-v5ea-study.tex` in this directory. The public extract contains the new section only.

[Earlier studies](../../README.md) · [Checksums](SHA256SUMS)
