# Complete-score, non-self allocation MH

For site i, let a be its current component. Freeze designs F, state paths, discounts and membership parameters for the allocation scan. Let D_k be the full state-transition log density, including all determinants and innovation quadratics, under the current sequential class summaries.

For candidate k != a, remove site i from a and add it to k. Define Delta_i(k) as the sum of the two candidate transition log densities minus their current values; set Delta_i(a)=0. The complete log score is H_i(k) = emission_i(k) + log membership_i(k) + Delta_i(k). Graph membership uses the current field; MoDE uses the current global weights. The initial-state and assignment-independent prior factors cancel.

Propose b != a with q(b|a) = exp(H_i(b)) / sum_{k!=a} exp(H_i(k)). The reverse probability is q(a|b) = exp(H_i(a)) / sum_{k!=b} exp(H_i(k)). The candidate assignments share the same fixed Z_-i; changing the reference label only adds a common constant to all H values.

The log acceptance ratio is therefore

```
LSE(H_i[-a]) - LSE(H_i[-b])
```

Accept when log(U) < min(0, log ratio). Higher-scoring proposals are always accepted. Compute the forward softmax around the largest alternative score, not around the current label's score. The original proposal instead uses emission plus membership over all labels (including the current label) and accepts using the transition-density correction. It remains a valid MH update for its stated fixed-design target.

Visit sites sequentially. Cache current transition densities, compute the source-removal density once and each destination-addition density, then update labels, sizes, totals and both cached densities together on acceptance. Rebuild guides after the scan. Keep the existing parameter updates. Recompute F only at the next sweep; an empty candidate keeps its frozen design during the current sweep. No forced merging or true labels enter this calculation.

This establishes fixed-design conditional detailed balance only. The inter-sweep empirical F refresh is not established as an invariant update of one global joint posterior. More accurate conditional proposals do not establish overall convergence. The new native routine is specific to the registered identity evolution and initial covariance diag(1,0.5,...) and must not be reused for arbitrary designs or priors without extending its checks.
