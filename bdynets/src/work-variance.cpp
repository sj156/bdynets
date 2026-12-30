// Independent-in-time Gaussian log-rate effects with the lognormal mean correction.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {
inline double sqr_re(double z) { return z * z; }

// Stepping out with a randomly split finite budget. The width may depend
// on the data and fixed conditioning variables, never on the old coordinate.
template <typename LogDensity>
double re_slice(double old, double width, LogDensity logp) {
  const double level = logp(old) - exp_rand();
  if (!std::isfinite(level) || !(width > 0.)) stop("Invalid RE-GLS slice start");
  double lo = old - width * unif_rand(), hi = lo + width;
  int l = static_cast<int>(32 * unif_rand()), r = 31 - l;
  while (l-- > 0 && logp(lo) > level) lo -= width;
  while (r-- > 0 && logp(hi) > level) hi += width;
  for (int i = 0; i < 200; ++i) {
    const double prop = lo + unif_rand() * (hi - lo);
    const double lp = logp(prop);
    if (std::isfinite(lp) && lp >= level) return prop;
    if (prop < old) lo = prop;
    else hi = prop;
  }
  stop("RE-GLS slice failed");
}

// Conditional density proportional to N(x | m,1/q) times
// exp(y * d*x - exp(offset + d*x)).
double re_cell(double x, double m, double q, double y, double d, double offset) {
  return re_slice(x, 3. / std::sqrt(q + y * d * d), [&](double z) {
    return -.5 * q * sqr_re(z-m) + y*d*z - std::exp(offset + d*z);
  });
}
} // namespace

// [[Rcpp::export]]
List variance_effects(NumericMatrix y, NumericMatrix fixed, NumericVector h,
                          NumericMatrix f, NumericMatrix precision,
                          double sigma, double omega, double sigma0, double volume, bool fraction) {
  const int n = y.nrow(), k = y.ncol();
  if (!(n>0 && k>0 && h.size()==n && f.nrow()==n && f.ncol()==k &&
        fixed.nrow()==n && fixed.ncol()==k && precision.nrow()==k && precision.ncol()==k &&
        sigma>0. && sigma0>0. && omega>0. && omega<1.))
    stop("Invalid RE-GLS update arguments");
  NumericVector H = clone(h);
  NumericMatrix G = clone(f);
  double a = sigma * std::sqrt(omega), b = sigma * std::sqrt(1.-omega);
  const double half = .5 * sigma * sigma;
  std::vector<double> graph_sum(k,0.), counts(n,0.), mu(n,0.), part(n,0.);
  double s = 0.;
  for (int j=0; j<k; ++j) {
    if (!(precision(j,j)>0.)) stop("Invalid RE-GLS precision");
    for (int i=0; i<k; ++i) graph_sum[j] += precision(i,j);
    s += graph_sum[j];
    for (int t=0; t<n; ++t) {
      counts[t] += y(t,j);
      mu[t] += std::exp(fixed(t,j) + b*G(t,j) - half);
    }
  }
  if (!(s>0.)) stop("Invalid RE-GLS precision sum");
  for (int t=0; t<n; ++t)
    H[t] = re_cell(H[t], 0., 1., counts[t], a, std::log(mu[t]));

  // Given the other sites, each time point has a scalar graph conditional.
  for (int pass=0; pass<2; ++pass) for (int i=0; i<k; ++i) {
    const int j = pass==0 ? i : k-i-1;
    const double q = precision(j,j);
    std::fill(part.begin(), part.end(), 0.);
    for (int l=0; l<k; ++l) if (l!=j && precision(l,j)!=0.) {
      const double w = -precision(l,j)/q;
      for (int t=0; t<n; ++t) part[t] += w * G(t,l);
    }
    for (int t=0; t<n; ++t)
      G(t,j) = re_cell(G(t,j), part[t], q, y(t,j), b, fixed(t,j) + a*H[t] - half);
  }

  // At fixed corrected log multiplier u = a H + b G - sigma^2/2,
  // v = 1'Q u / s has variance a^2 + b^2/s, s = 1'Q1. Independent
  // contrasts w = u - v have precision Q/b^2 on the (k-1)-dimensional
  // subspace 1'Q w = 0. Marginalize the common component in this step.
  std::vector<double> v(n,0.);
  for (int j=0; j<k; ++j) for (int t=0; t<n; ++t)
    v[t] += graph_sum[j] * G(t,j) / s;
  for (int j=0; j<k; ++j) for (int t=0; t<n; ++t)
    G(t,j) = b * (G(t,j)-v[t]);
  double mean = 0., ss = 0., css = 0.;
  for (int t=0; t<n; ++t) {
    v[t] = a*H[t] + b*v[t] - half;
    mean += v[t]/n;
  }
  for (double z : v) ss += sqr_re(z-mean);
  for (int j=0; j<k; ++j) for (int i=0; i<k; ++i) if (precision(i,j)!=0.) {
    double d = 0.;
    for (int t=0; t<n; ++t) d += G(t,i)*G(t,j);
    css += precision(i,j) * d;
  }
  // t = sigma^2, D = volume * expm1(t), tau = sqrt(D).
  // Jacobian from (log a,log b) to (tau,omega) is proportional to
  // a^2 b^2 exp(t) / (t sqrt(D)). volume is fixed in this conditional.
  // Fraction: tau density proportional to (1 + tau^2)^(-7/2), inducing
  // D/(1+D) ~ Beta(1/2,3). Light: tau ~ half-normal(sigma0).
  if (!(volume > 0 && std::isfinite(volume))) stop("Invalid reference volume");
  auto lp = [&](double l, double r) {
    const double t = std::exp(2*l) + std::exp(2*r);
    if (!(t>0 && std::isfinite(t))) return R_NegInf;
    const double logD = std::log(volume) + t + std::log(-std::expm1(-t));
    const double prior = fraction ?
      -3.5*(std::max(logD,0.)+std::log1p(std::exp(-std::abs(logD)))) :
      -.5*std::exp(logD)/sqr_re(sigma0);
    return 2*(l+r) - std::log(t) + t - .5*logD + prior;
  };
  auto centered = [&](double l, double r) {
    const double a2 = std::exp(2*l), b2 = std::exp(2*r), var = a2 + b2/s;
    return lp(l,r) - n*(k-1.)*r - .5*css/b2 - .5*n*std::log(var)
      - .5*(ss + n*sqr_re(mean + .5*(a2+b2)))/var;
  };
  double l = std::log(a), r = std::log(b);
  l = re_slice(l, 3./std::sqrt(n), [&](double x){ return centered(x,r); });
  r = re_slice(r, 3./std::sqrt(double(n)*k), [&](double x){ return centered(l,x); });
  a = std::exp(l);
  b = std::exp(r);
  const double var = a*a + b*b/s;
  // Refresh the Gaussian decomposition at fixed u. The common and graph
  // mean coordinates use opposite signs of the same independent draw.
  for (int t=0; t<n; ++t) {
    const double z = norm_rand()/std::sqrt(s*var);
    const double m = (v[t]+.5*(a*a+b*b))/var;
    H[t] = a*m + b*z;
    part[t] = b*m/s - a*z;
  }
  for (int j=0; j<k; ++j) for (int t=0; t<n; ++t)
    G(t,j) = G(t,j)/b + part[t];

  // Noncentered moves at fixed H,G, including both mean corrections.
  std::fill(mu.begin(), mu.end(), 0.);
  for (int j=0; j<k; ++j) for (int t=0; t<n; ++t)
    mu[t] += std::exp(fixed(t,j) + b*G(t,j) - .5*b*b);
  l = re_slice(l, .25, [&](double x) {
    const double p = std::exp(x);
    double val = lp(x,r);
    for (int t=0; t<n; ++t) {
      const double e = p*H[t] - .5*p*p;
      val += counts[t]*e - mu[t]*std::exp(e);
    }
    return val;
  });
  a = std::exp(l);
  for (int t=0; t<n; ++t) part[t] = a*H[t] - .5*a*a;
  r = re_slice(r, .15, [&](double x) {
    const double p = std::exp(x);
    double val = lp(l,x);
    for (int j=0; j<k; ++j) for (int t=0; t<n; ++t) {
      const double e = p*G(t,j) - .5*p*p;
      val += y(t,j)*e - std::exp(fixed(t,j) + part[t] + e);
    }
    return val;
  });
  b = std::exp(r);
  return List::create(_["h"]=H, _["f"]=G, _["sigma"]=std::hypot(a,b),
                      _["omega"]=a*a/(a*a+b*b));
}
