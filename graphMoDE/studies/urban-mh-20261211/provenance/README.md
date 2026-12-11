# Source and result provenance

The aggregate synthetic input is the original `urban-population-two-bridges-20261209-v1` realization, source commit `c71c84b8993564108737548c7efd9723409399f2`. Original Exp-W and MoDE source commits are recorded in their configurations. Both complete-score fits used scientific source commit `78419473976130dc380a647313c321fb167ea478`; completion summaries were added at `845d0b4`, and selected-parameter reporting at `13f7bbf`.

The public upstream base is `1a1bf312be66e1e2b5c23a4612d43ea9387b5716`. The existing public `gmde-validation.R`, `gmde-allocation.R`, `gmde-discount.R`, `gmde-dynamic.R`, `gmde-discount.cpp` and `gmde-dynamic.cpp` were byte-identical to the registered runtime sources used by the completed fits. The Rcpp wrapper difference consists of unrelated newer GLS entries, retained unchanged. Missing helper modules were ported individually; historical Git metadata, DLLs and chain payloads were not copied.

`source-files.json` gives source hashes for transferred files. `original-kernel-checks.json` is the saved pre-run deterministic validation, not a newly launched experiment. `publication-kernel-checks.json` validates the rebuilt public native registration and fixed-input MH behavior without RNG draws. `SHA256SUMS` in the study root hashes all published study files except itself.

Publication changes paths, English reporting and native registration only. Fitting kernels retain their scientific source bodies. The paper adds Section 3.5 and extends Section 4; Sections 1, 2, 3.1-3.4, 5 and the appendix are preserved. Full selected-parameter PDF plots use the previously extracted saved samples. No new MCMC, data realization or posterior-diagnostic rerun produced this publication.
