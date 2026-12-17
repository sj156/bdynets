// SPDX-License-Identifier: MIT
#pragma once
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace mcmc_kernels {
// Column-major input (n x p) and output (p x p). Preserve the serial GLS
// reduction order, with eight independent sums for vectorization.
inline void gram(const double* design, int n, int p, double* out) {
    for (int j = 0; j < p; ++j) {
        const double* x = design + std::size_t(j)*n;
        for (int k = 0; k <= j; ++k) {
            const double* y = design + std::size_t(k)*n;
            double partial[8] = {};
            int i = 0;
            for (; i <= n - 8; i += 8)
                for (int lane = 0; lane < 8; ++lane)
                    partial[lane] += x[i + lane] * y[i + lane];
            double sum = std::accumulate(partial, partial + 8, 0.0);
            for (; i < n; ++i) sum += x[i] * y[i];
            out[std::size_t(j)*p+k] = out[std::size_t(k)*p+j] = sum;
        }
    }
}

// Small state matrices below are row-major. Use the symmetric part of
// propagated covariances, without adding jitter or clipping eigenvalues.
namespace small {
using Vec = std::vector<double>;
inline Vec lower(const Vec& a, int p) {
    Vec l(a.size(), 0);
    for (int i = 0; i < p; ++i) for (int j = 0; j <= i; ++j) {
        double x = a[i*p+j];
        if (x != a[j*p+i]) x = x/2 + a[j*p+i]/2;
        for (int k = 0; k < j; ++k) x -= l[i*p+k]*l[j*p+k];
        if (i == j) {
            if (!(x > 0) || !std::isfinite(x))
                throw std::domain_error("Covariance is not positive definite; no jitter applied.");
            l[i*p+i] = std::sqrt(x);
        } else l[i*p+j] = x/l[j*p+j];
    }
    return l;
}
inline Vec product(const Vec& a, const Vec& x, int p) {
    Vec y(p);
    for (int i = 0; i < p; ++i)
        for (int j = 0; j < p; ++j) y[i] += a[i*p+j]*x[j];
    return y;
}
} // namespace small
} // namespace mcmc_kernels
