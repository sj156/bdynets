# Urban population MH modules

[Simulation index](../../graphMoDE/README.md) · [Five-version comparison](../../graphMoDE/studies/urban-allocation-20261214/README.md) · [Loading and reproduction](../../graphMoDE/studies/urban-allocation-20261214/REPRODUCE.md)

## V0 · Original allocation rule

The [Exp-W sweep](gmde-urban-sweep.R) and [MoDE sweep](gmde-urban-mode.R) implement Section 3.3. Both use the incoming memberships to build `.gmde_urban_contexts` once per sweep. For each site the proposal weights are the Poisson likelihood times the gate probabilities over all ten labels. A proposal of the current label leaves the site unchanged.

For a move from a to b, these weights cancel in the Metropolis ratio. The shared [transition correction](gmde-selector-design.R) rebuilds both guides. The log acceptance ratio before truncation is the change in the sum of the two complete transition log densities. On acceptance the labels, totals, counts and guides change together. The state paths remain fixed during this scan.

Version I moves the transition term into the proposal score and excludes the current label. Both rules condition on a fixed design within the sweep. The across-sweep refresh alone provides no proof of a common global target. Versions II to IV rebuild the affected designs for each candidate.

[Matched configurations](../../graphMoDE/studies/urban-allocation-20261214/config/) · [Site movements](../../graphMoDE/studies/urban-allocation-20261214/results/five-version-movement.csv) · [Classifications and traces](../../graphMoDE/studies/urban-allocation-20261214/README.md#original-allocation-rule)

## Versions II to IV

All functions are in this directory. Use the [study loader](../../graphMoDE/studies/urban-allocation-20261214/scripts/load-core.R) in a fresh R process. The original `.gmde_urban_fullscore_sweep` remains the version I entry point. Later versions use `.gmde_urban_candidate_sweep`. Shared density, log-sum-exp and initialization helpers keep their original definitions.

- [Lag design](gmde-urban-candidate.R) uses strictly past counts, including recorded prehistory, and zeros for empty-group lag entries.
- [Version II and the shared sweep](gmde-urban-candidate.R) rebuild the two candidate designs and innovation covariances. The score includes the change in every affected member's Poisson log likelihood, the two path densities and the gate log ratio.
- [Version III](gmde-urban-transport.R) also reconstructs both paths at fixed standardized coordinates. The [block solver](gmde_urban_transport.cpp) uses RcppEigen. The sparse implementation provides a reference.

Let $x_k=m_k+L_ku_k$ include time zero. The local Gaussian has mean at the conditional mode and precision $R_k^T R_k$, with $L_k=R_k^{-1}$. For an affected expert the Jacobian contributes the change in $\log|\det L_k|$. Thus the transformed score is the sum of the gate change and the two changes in $C_k=\ell_k+\log g_k-\log r_k$, where $g_k$ is the Gaussian path density and $r_k$ the working density. Empty experts have $C_k=0$. Standardized coordinates stay in their own expert. The dimensions may differ across experts.

Write $s_j$ for the candidate target weight, at fixed physical paths in II or fixed standardized coordinates in III. At current site label $a$, use $B_a=\sum_{j\ne a}s_j$ and propose $b$ with probability $s_b/B_a$. The reverse weight is $s_a/B_b$. Acceptance is $\min(1,B_a/B_b)$. The two directed flows equal $s_a s_b/\max(B_a,B_b)$ up to a common factor. Discounts and gates stay fixed during this scan. On rejection retain the full state. After the scan update discounts and other parameters using the accepted designs.

## Version IV · Whole-group order MH

After the version III site scan and before updating discounts, `.gmde_order_step` in [gmde-urban-transport.R](gmde-urban-transport.R) selects one unordered pair. For $a<b$ the probability is

$$q_{ab}=\frac{1}{2\binom K2}+\frac{\mathbf{1}\{b=a+1\}}{2(K-1)}.$$

Membership sets, discounts and gate columns (or MoDE weights) move together. Each expert retains its own dimension and standardized path coordinate. Both new designs and path maps are built from the incoming groups. Two empty experts give a self-loop. A group can move to an empty expert or trade orders with a second occupied group. Pairwise co-membership stays fixed.

Applying the same pair twice restores the state. The proposal is symmetric. The shared field covariance, symmetric Dirichlet weights and identical discount priors make the relevant prior and gate factors invariant. With $C_k$ evaluated at the discount assigned to expert $k$, use

$$\log r_{ab} = (C'_a-C_a)+(C'_b-C_b).$$

Accept with probability $\min(1,\exp(\log r_{ab}))$. The two changes in log determinant are already included in these scores. A rejection preserves both paths and their cached quantities. Keep `result$order_move` separate from `result$moves`. To reconstruct the final allocation, apply the accepted pair permutation after all site decisions.

[Fixed-pair checks](../../graphMoDE/studies/urban-allocation-20261214/scripts/check-order.R) cover the inverse map, probability flow, determinant, gate symmetries, pairwise membership, rejection and empty pairs for both models. The [pre-IV snapshot](https://github.com/sj156/bdynets/tree/d4a6e8ce22b8061b7a9321334f29986df7c11392/bdynets/R) retains the original publication layout.

## Version I · Original complete-score implementation

The [lagged urban baseline](../../graphMoDE/studies/urban-lagged-20261213/README.md) uses the same ten Poisson experts in Exp-W and MoDE. Both model configurations set `first_lag = 1`, `rho = 5` and `discount_bounds = c(0.8, 0.999)`. The narrower interval (0.9, 0.999) applies only when drawing initial discounts.

## Observation and allocation updates

For expert k, `.gmde_urban_contexts` uses an intercept followed by the log of one plus the group mean count at each of lags 1 through k. The incoming allocation determines the group totals and sizes. Empty groups have zero entries after the intercept. The design is fixed until the next sweep. Omitting `first_lag` preserves the lags 0 through k − 1 used in the [December 11 four-fit study](../../graphMoDE/studies/urban-mh-20261211/README.md).

The [complete-score kernel](gmde-urban-fullscore.R) scores all destinations with the emission, membership and affected transition terms. It excludes the current label from the proposal and applies the reverse-proposal correction. The [baseline checks](../../graphMoDE/studies/urban-lagged-20261213/scripts/check-core.R) cover both lag conventions, empty groups, history length, transition scores, balance and sequential updates.

## Source files

- `gmde-urban-population.R`: the original synthetic data generator.
- `gmde-urban-sweep.R`: fixed-within-sweep observation designs, graph-model initialization and original MH sweep.
- `gmde-urban-mode.R`: graph-free MoDE with its original global Dirichlet weights and MH sweep.
- `gmde-urban-fullscore.R`: shared complete-score, non-self proposal and corrected allocation update; other parameter kernels are unchanged.
- `gmde_expw_conditional_hmc.R`, `gmde_expw_graph_hmc.R`, `paper-hmc.R`: existing conditional graph-parameter machinery and arbitrary-road geometry used by the recorded Exp-W fits.
- `gmde-selector-design.R`, `gmde-first-count-start.R`: reused allocation correction and first-count initialization helpers.
- `gmde-urban-parameter-traces.R`: English reporting from already saved parameter draws; no fitting.

The optimized transition density is in `../src/gmde-urban-fullscore.cpp` and is registered with six arguments in `../src/RcppExports.cpp`. It is specialized to the study's identity evolution and initial covariance. The public package's existing guide, path and emission modules are reused, not duplicated.

The allocation detailed-balance argument is conditional on fixed designs. Across-sweep design refresh and inadequate allocation mixing remain limitations. See the study's algorithm, checks and provenance before interpreting the saved results.
