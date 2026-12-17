// SPDX-License-Identifier: MIT
#pragma once
#include <cmath>
#include <algorithm>

namespace mcmc_kernels {
// Log mass up to the data-only factorial. Include any log exposure in x.
// The caller chooses precision, including graphMoDE's long-double sum.
template<class Real>
inline Real poisson_term(Real y, Real x) {
    return y*x - std::exp(x);
}
inline double bernoulli_term(double y, double x) {
    return y*x - std::max(x, 0.0) - std::log1p(std::exp(-std::abs(x)));
}
}
