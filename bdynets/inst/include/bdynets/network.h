// SPDX-License-Identifier: MIT
#pragma once
#include <cstddef>
namespace mcmc_kernels {
// Inner product for two rows of a column-major latent position matrix.
inline double edge_inner(const double* z, int n, int d, int i, int j) {
    double sum = 0;
    for (int h = 0; h < d; ++h) {
        const double* col = z + std::size_t(h)*n;
        sum += col[i]*col[j];
    }
    return sum;
}

// For a centered node update, z_i changes by c_i * delta, including
// endpoints outside the proposed node. Projections are z_i' delta.
inline double edge_change(double ci, double cj, double pi, double pj, double norm2) {
    return ci*pj + cj*pi + ci*cj*norm2;
}
}
