// SPDX-License-Identifier: MIT
#pragma once
#include "linalg.h"
#include <limits>

namespace mcmc_kernels::small {
// Gaussian observation exp(h f'x - w (f'x)^2/2). The caller supplies
// a predicted mean and covariance, including the transition variance.
inline void observe(Vec& m, Vec& c, const Vec& f, double w, double h, int p) {
    const Vec root = lower(c, p); // validate even on zero-information rows
    const Vec v = product(c, f, p);
    const double q = std::inner_product(f.begin(), f.end(), v.begin(), 0.0);
    const double eta = std::inner_product(f.begin(), f.end(), m.begin(), 0.0);
    const double den = 1 + w*q;
    if (q < 0 || !std::isfinite(den))
        throw std::domain_error("Invalid Gaussian innovation variance.");
    const double shift = (h - w*eta)/den;
    for (int i = 0; i < p; ++i) m[i] += v[i]*shift;
    if (den < 1/std::sqrt(std::numeric_limits<double>::epsilon())) {
        for (int i = 0; i < p; ++i) for (int j = 0; j <= i; ++j)
            c[i*p+j] = c[j*p+i] = (c[i*p+j] + c[j*p+i])/2 - (w/den)*v[i]*v[j];
        return;
    }
    // Joseph form for highly informative observations. Avoid losing a
    // small posterior variance by subtraction of nearly equal variances.
    Vec a = root;
    for (int j = 0; j < p; ++j) {
        double u = 0;
        for (int i = j; i < p; ++i) u += f[i]*root[i*p+j];
        for (int i = 0; i < p; ++i) a[i*p+j] -= (w/den)*v[i]*u;
    }
    for (int i = 0; i < p; ++i) for (int j = 0; j <= i; ++j) {
        double x = (w/den)*v[i]*v[j]/den;
        for (int k = 0; k < p; ++k) x += a[i*p+k]*a[j*p+k];
        c[i*p+j] = c[j*p+i] = x;
    }
}

// Draw from x ~ N(m, LL') conditional on next ~ N(Gx, WW').
// Whiten the transition to e = Vz + noise, x = m + Lz. Reverse Cholesky
// I + V'V = U U' makes L U^(-T) the lower posterior root, so supplied
// normals retain their original ordering. No explicit matrix inverses.
inline Vec backward(const Vec& m, const Vec& l, const Vec& g, const Vec& w,
                    const Vec& next, Vec noise, int p) {
    Vec v(l.size()), e(p);
    for (int i = 0; i < p; ++i) {
        double r = next[i];
        for (int k = 0; k < p; ++k) r -= g[i*p+k]*m[k];
        for (int k = 0; k < i; ++k) r -= w[i*p+k]*e[k];
        e[i] = r/w[i*p+i];
        for (int j = 0; j < p; ++j) {
            double x = 0;
            for (int k = j; k < p; ++k) x += g[i*p+k]*l[k*p+j];
            for (int k = 0; k < i; ++k) x -= w[i*p+k]*v[k*p+j];
            v[i*p+j] = x/w[i*p+i];
        }
    }
    Vec u(l.size()), y(p);
    for (int i = p-1; i >= 0; --i) {
        for (int j = p-1; j >= i; --j) {
            double x = i == j ? 1 : 0;
            for (int k = 0; k < p; ++k) x += v[k*p+i]*v[k*p+j];
            for (int k = j+1; k < p; ++k) x -= u[i*p+k]*u[j*p+k];
            if (i == j) {
                if (!(x > 0) || !std::isfinite(x))
                    throw std::domain_error("Invalid backward precision; no jitter applied.");
                u[i*p+i] = std::sqrt(x);
            } else u[i*p+j] = x/u[j*p+j];
        }
        double x = 0;
        for (int k = 0; k < p; ++k) x += v[k*p+i]*e[k];
        for (int k = i+1; k < p; ++k) x -= u[i*p+k]*y[k];
        y[i] = x/u[i*p+i];
    }
    for (int i = 0; i < p; ++i) {
        double x = y[i] + noise[i];
        for (int k = 0; k < i; ++k) x -= u[k*p+i]*noise[k];
        noise[i] = x/u[i*p+i];
    }
    return product(l, noise, p); // displacement from m
}
} // namespace mcmc_kernels::small
