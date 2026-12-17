// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace mcmc_kernels {
struct Trigamma {
    double value;
    double slope;
};

// Positive-argument recurrence followed by the Euler-Maclaurin expansion.
// At x >= 12 the first omitted term is below double-precision roundoff.
inline Trigamma trigamma_with_slope(double x) {
    double value = 0, slope = 0;
    while (x < 12) {
        double inv = 1 / x;
        value += inv * inv;
        slope -= 2 * inv * inv * inv;
        ++x;
    }
    const double u = 1 / x, z = u * u;
    const double coefficients[] = {1./6, -1./30, 1./42, -1./30,
                                   5./66, -691./2730, 7./6};
    double series = 0, deriv = 0;
    for (int j = 6; j >= 0; --j) {
        series = series * z + coefficients[j];
        deriv = deriv * z + (2*j + 3) * coefficients[j];
    }
    return {value + u + .5*z + u*z*series,
            slope - z*(1 + u + z*deriv)};
}

inline double inverse_trigamma(double v, double tolerance=5e-14, int limit=40) {
    if (!(v > 0) || !std::isfinite(v)) throw std::runtime_error("Invalid predictor variance");
    double lo = std::max(1/v, 1/std::sqrt(v)), hi = 1/v + 1/std::sqrt(v);
    if (!std::isfinite(hi)) throw std::runtime_error("Inverse-trigamma bracket is not representable.");
    double x = std::min(hi,std::max(lo,1/v + .5));
    for (int j = 0; j < limit; ++j) {
        const auto at = trigamma_with_slope(x);
        const double residual = at.value - v;
        if (std::abs(residual) <= tolerance*v) return x;
        if (residual > 0) lo = x; else hi = x;
        const double next = x - residual / at.slope;
        x = next > lo && next < hi ? next : lo + (hi-lo)/2;
    }
    throw std::runtime_error("Inverse trigamma did not converge");
}

} // namespace mcmc_kernels
