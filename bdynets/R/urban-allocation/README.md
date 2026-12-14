# Allocation updates for lagged Poisson experts

The [original complete-score update](../gmde-urban-fullscore.R) and its [fixed-design study](../../../graphMoDE/studies/urban-lagged-20261213/README.md) remain the version I reference. The files in this directory implement two subsequent research versions. The [loader](../../../graphMoDE/studies/urban-allocation-20261214/scripts/load-core.R) sources these modules only for versions II and III in a fresh R process.

- [Lag design](gmde-urban-sweep.R) uses strictly past counts, including recorded prehistory, and zeros for empty-group lag entries.
- [Version II and the shared sweep](gmde-urban-fullscore.R) rebuild the two candidate designs and innovation covariances. The score includes the change in every affected member's Poisson log likelihood, the two path densities and the gate log ratio.
- [Version III](gmde-urban-transport.R) also reconstructs both paths at fixed standardized coordinates. The [block solver](gmde_urban_transport.cpp) uses RcppEigen. The sparse implementation provides a reference.

Let $x_k=m_k+L_ku_k$ include time zero. The local Gaussian has mean at the conditional mode and precision $R_k^T R_k$, with $L_k=R_k^{-1}$. For an affected expert the Jacobian contributes the change in $\log|\det L_k|$. Thus the transformed score is the sum of the gate change and the two changes in $C_k=\ell_k+\log g_k-\log r_k$, where $g_k$ is the Gaussian path density and $r_k$ the working density. Empty experts have $C_k=0$. Standardized coordinates stay in their own expert. The dimensions may differ across experts.

Write $s_j$ for the candidate target weight, at fixed physical paths in II or fixed standardized coordinates in III. At current site label $a$, use $B_a=\sum_{j\ne a}s_j$ and propose $b$ with probability $s_b/B_a$. The reverse weight is $s_a/B_b$. Acceptance is $\min(1,B_a/B_b)$. The two directed flows equal $s_a s_b/\max(B_a,B_b)$ up to a common factor. Discounts and gates stay fixed during this scan. On rejection retain the full state. After the scan update discounts and other parameters using the accepted designs.

[Fixed-input checks and reproduction](../../../graphMoDE/studies/urban-allocation-20261214/REPRODUCE.md) · [Classifications and trace plots](../../../graphMoDE/studies/urban-allocation-20261214/README.md)
