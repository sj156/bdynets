# Urban-study limitations

[V0 and versions I to IV](studies/urban-allocation-20261214/README.md) use the same synthetic week. Versions III and IV recover all five groups in every retained draw. For both gates the version IV likelihood still fails the original convergence criteria. No retained order change was accepted. Neither reliable lag-order probabilities nor a gate ranking follow from this experiment.

V0 and I condition on the lag vectors during each site scan. The matched comparison changes both the proposal score and whether the current label can be drawn. It cannot separate these two effects. Self-proposals in V0 are counted as visits only. The earlier December 11 fits used different settings.

## Earlier design

The [December 11 study](studies/urban-mh-20261211/README.md#results-and-limitations) improves partition recovery but has no retained allocation moves in the improved fits, no five-class retained draws, failed convergence checks, and an unresolved posterior interpretation for the inter-sweep design refresh. The figure summaries must not be treated as converged posterior inference.

# Historical pilot limitations

> **Historical record.** The numerical and resource notes below describe the earlier shared-innovation pilot. The scripts are available in the [archived revision](https://github.com/sj156/bdynets/tree/079e42ec58efe6c62cfab5a8b2d90cf5cb2bf58e/graphMoDE). See the [historical November study](studies/section41-eight-20261113/README.md#what-the-chains-explored) for its results.

The initial 2026-10-15 core pilot stopped before 4000 iterations at an SE-W bandwidth proposal whose two normalized positive weights were about 2.24e-344 and 1.51e-379. The old guard and its original trajectories remain retained. This release implements an explicitly approved controlled binary64 approximation: retain logical support and all finite log weights, and allow only genuinely unrepresentable matrix entries to round to zero. There is no larger numerical cutoff, changed bandwidth prior, or NN edge deletion.

For nu=1, the positive regularizer a=2/kappa^2 bounds the effect of these entries on the normalized covariance, principal root and gate target. Frozen engineering residual checks compare the ordinary spectral result with an independent Cholesky-inverse covariance/root path. Checks raise errors on excess diagnostics; they do not turn numerical errors into MH rejections. This is not rigorous interval-certified MH: ordinary arithmetic and transcendental operations are not enclosed by outward-rounded intervals. Overflow, unrepresentable regularizers or excessive residuals can still stop a chain. Full core convergence and predictive comparisons remain unestablished.

The exact original failing proposal was replayed from its retained state/RNG. It passed the new diagnostics and was naturally rejected by the unchanged MH test, after which the transition completed. This single-step verification is not proof that the entire pilot finishes or mixes. The portable controller now allows valid peer chains to finish after a chain failure. It still does not automatically retry or resume arbitrary interrupted experiments.

Resource/time-limit and supervisor exceptions are not treated like a single chain failure. The controller records the event and suspends its active writers with SIGSTOP, retaining in-memory state and accepted disk checkpoints, instead of draining them past a resource limit. Partial files are not accepted checkpoints; resuming suspended processes requires inspection. The portable core command stops after the4000-stage diagnostic even when the diagnostic recommends8000; any extension requires a separate explicit decision.

The preceding public commit cb273d26810a563ffeddcb7f0d1556fe30f12d1d also overwrote C's own calibrated kappa prior center with the W reference. This release corrects that configuration: only Exp-W and SE-W share the fixed Exp-reference center; C retains its own binary-adjacency calibration (2.0000 on the 121-node path). Old C chains must not be reused as draws from the corrected prior. Original run records and failures are retained outside Git.
