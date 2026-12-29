// Adaptive GLS. Gaussian-copula amplitudes and graph-field reparameterizations.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {
inline double softplus1(double x) {
  return std::max(0., x) + std::log1p(std::exp(-std::abs(x)));
}
inline double obs(double eta, double y, double r, double logr) {
  return y * eta - (std::isinf(r) ? std::exp(eta) : (r + y) * softplus1(eta - logr));
}
// Use a small tail probability for either sign to avoid rounding Phi(z) to 1.
inline double localScale(double z) {
  double small = std::tan(M_PI_2 * R::pnorm(-std::abs(z), 0., 1., 1, 0));
  return z > 0 ? 1. / small : small;
}
inline double capScale(double x, double cap) { return cap * x / std::hypot(x, cap); }

} // namespace

// The conditional copula CDF is uniform. Keep f/amp and a=h-rowMeans(f)
// fixed and include the change in the anchored AR prior of h.
// [[Rcpp::export(name = ".agls_siteScales")]]
List agls_siteScales(NumericMatrix f, NumericMatrix off, NumericMatrix Y, NumericVector amp,
                     NumericVector z0, double tau, double cap, double r,
                     NumericMatrix precision, IntegerVector order, NumericVector h, double phi,
                     NumericVector qt) {
  int n = f.nrow(), k = f.ncol();
  double logr = std::log(r);
  if (k < 1 || n < 1 || off.nrow() != n || off.ncol() != k || Y.nrow() != n || Y.ncol() != k ||
      h.size() != n || qt.size() != n || amp.size() != k || z0.size() != k ||
      precision.nrow() != k || precision.ncol() != k || order.size() != k ||
      !(r > 0. && cap > 0. && tau > 0. && std::isfinite(phi)))
    stop("invalid site scale inputs");
  NumericMatrix F(n, k);
  NumericVector z = clone(z0), s(k), raw(k), level = clone(h), unit(n);
  for (double q : qt)
    if (!(q > 0. && std::isfinite(q)))
      stop("invalid innovation SD");
  for (int idx : order) {
    if (idx < 1 || idx > k)
      stop("invalid receiver");
    int i = idx - 1;
    if (s[i] != 0. || !(amp[i] > 0. && precision(i, i) > 0.))
      stop("invalid scale order or parameters");
    double sd = 1 / std::sqrt(precision(i, i)), m = 0;
    for (int j = 0; j < k; j++)
      if (i != j && precision(j, i) != 0)
        m -= precision(j, i) * z[j] / precision(i, i);
    // The change in h is linear in b-amp[i]. Evaluate its log-prior
    // difference as a quadratic in that scalar for all slice proposals.
    double score = 0., info = 0.;
    for (int t = 0; t < n; t++) {
      unit[t] = f(t, i) / amp[i];
      const double e = (level[t] - (t ? phi * level[t - 1] : 0.)) / qt[t];
      const double u = (unit[t] - (t ? phi * unit[t - 1] : 0.)) / (k * qt[t]);
      score -= e * u;
      info += u * u;
    }
    auto ll = [&](double b) {
      const double delta = b - amp[i];
      double v = delta * (score - .5 * delta * info);
      for (int t = 0; t < n; t++)
        v += obs(off(t, i) + b * unit[t], Y(t, i), r, logr);
      return v;
    };
    double l = 0, hi = 1, lev = ll(amp[i]) + std::log(unif_rand());
    if (!std::isfinite(lev))
      stop("invalid site scale density");
    for (int it = 0;; it++) {
      if (it > 200)
        stop("copula slice failed");
      double u = R::runif(l, hi), a = m + sd * R::qnorm(u, 0., 1., 1, 0);
      double x = tau * localScale(a), b = capScale(x, cap);
      if (b > 0 && std::isfinite(b) && ll(b) >= lev) {
        z[i] = a;
        raw[i] = x;
        s[i] = b;
        for (int t = 0; t < n; t++) {
          F(t, i) = b * unit[t];
          level[t] += (F(t, i) - f(t, i)) / k;
        }
        break;
      }
      if (a < z[i])
        l = u;
      else
        hi = u;
    }
  }
  return List::create(_["raw"] = raw, _["amp"] = s, _["z"] = z, _["f"] = F);
}

// Work at fixed raw=tau*lambda. Include both the Gaussian copula density
// and the independent half-Cauchy Jacobians. The half-Cauchy prior on tau
// is uniform in atan(tau/t0). Lower triangle of the precision in triplets.
// [[Rcpp::export(name = ".agls_globalKernel")]]
List agls_globalKernel(double tau, NumericVector raw, NumericVector diagonal,
                       IntegerVector row, IntegerVector col, NumericVector value) {
  int k = raw.size();
  NumericVector z(k);
  double v = 0;
  if (!(tau > 0.) || diagonal.size() != k || row.size() != value.size() ||
      col.size() != value.size())
    stop("invalid copula triplets");
  for (int j = 0; j < value.size(); j++)
    if (row[j] < 1 || row[j] > k || col[j] < 1 || col[j] > k)
      stop("invalid copula index");
  for (int i = 0; i < k; i++) {
    // log density of a scaled half-Cauchy plus the diagonal copula correction.
    bool hi = raw[i] > tau;
    double p = 2 / M_PI * std::atan(hi ? tau / raw[i] : raw[i] / tau);
    z[i] = R::qnorm(p, 0., 1., !hi, 0);
    v += std::log(tau) - std::log(tau * tau + raw[i] * raw[i]) -
         .5 * (diagonal[i] - 1) * z[i] * z[i];
  }
  for (int j = 0; j < value.size(); j++)
    v -= value[j] * z[row[j] - 1] * z[col[j] - 1];
  return List::create(_["ll"] = v, _["z"] = z);
}

// Exact changes of coordinates for the single additive disturbance.
// The graph state has one row per time and one column per receiver.
namespace {
double sq(double x) { return x * x; }
double amplitude(double v, double tau, double cap) {
  double s = std::tan(M_PI_2 * R::pnorm(-std::abs(v), 0., 1., 1, 0));
  return v > 0 ? cap * tau / std::hypot(tau, cap * s)
               : cap * (tau * s) / std::hypot(cap, tau * s);
}
void check(NumericMatrix z, NumericMatrix Q, NumericVector d, double rho) {
  int k = z.ncol();
  if (z.nrow() < 1 || k < 1 || d.size() != k || Q.nrow() != k || Q.ncol() != k ||
      !(std::abs(rho) < 1))
    stop("invalid field arguments");
  for (int j = 0; j < k; j++)
    if (!(d[j] > 0 && Q(j, j) > 0))
      stop("invalid scale or precision");
}
void refresh(NumericMatrix &z, const NumericMatrix &Q, NumericVector d, double rho,
             const NumericVector &noise) {
  const int k = z.ncol(), n = z.nrow();
  if (noise.size() != n)
    stop("invalid null noise");
  std::vector<double> v(k), a(k);
  double mn = *std::min_element(d.begin(), d.end()), s = 0;
  for (int j = 0; j < k; j++)
    v[j] = mn / d[j];
  for (int j = 0; j < k; j++) {
    for (int i = 0; i < k; i++)
      a[j] += v[i] * Q(i, j);
    s += a[j] * v[j];
  }
  if (!(s > 0.))
    stop("invalid precision");
  double e = 0;
  for (int t = 0; t < n; t++) {
    e = t ? rho * e + std::sqrt(1. - sq(rho)) * noise[t] : noise[0];
    double b = 0.;
    for (int j = 0; j < k; j++)
      b += a[j] * z(t, j);
    double y = e / std::sqrt(s) - b / s;
    for (int j = 0; j < k; j++)
      z(t, j) += v[j] * y;
  }
}
void innovation(const double *x, double *a, int n, double rho) {
  const double w = 1. / std::sqrt(1. - sq(rho));
  a[0] = x[0];
  for (int t = 1; t < n; t++)
    a[t] = (x[t] - rho * x[t - 1]) * w;
}
} // namespace
// [[Rcpp::export(name = ".agls_nullRefresh")]]
NumericMatrix agls_nullRefresh(NumericMatrix Z, NumericMatrix Q, NumericVector d, double rho,
                               NumericVector noise) {
  check(Z, Q, d, rho);
  NumericMatrix z = clone(Z);
  refresh(z, Q, d, rho, noise);
  return z;
}
// [[Rcpp::export(name = ".agls_centeredField")]]
List agls_centeredField(NumericMatrix Z, NumericMatrix Q, NumericVector d0, double rho,
                        NumericVector score, double tau, double cap, IntegerVector order,
                        NumericVector test) {
  check(Z, Q, d0, rho);
  int n = Z.nrow(), k = Z.ncol();
  if (!(tau > 0 && cap > 0) || score.size() != k ||
      (test.size() && test.size() != order.size()))
    stop("bad prior");
  NumericMatrix z = clone(Z), u(n, k);
  NumericVector v = clone(score), d = clone(d0), ratio(order.size());
  for (int i = 0; i < k; i++) {
    innovation(&z(0, i), &u(0, i), n, rho);
    if (std::abs(amplitude(v[i], tau, cap) - d[i]) > 1.e-8 * d[i])
      stop("inconsistent copula scale");
  }
  for (int p = 0; p < order.size(); p++) {
    if (order[p] < 1 || order[p] > k)
      stop("invalid receiver");
    int i = order[p] - 1;
    double a = 0., b = 0., c = 0.;
    for (int t = 0; t < n; t++)
      a += sq(u(t, i));
    a *= Q(i, i);
    for (int j = 0; j < k; j++)
      if (i != j && Q(j, i) != 0.) {
        c += Q(j, i) * v[j];
        double s = 0.;
        for (int t = 0; t < n; t++)
          s += u(t, j) * u(t, i);
        b += Q(j, i) * s;
      }
    auto ll = [&](double x) {
      double dn = amplitude(x, tau, cap);
      if (!(dn > 0.))
        return R_NegInf;
      double r = d[i] / dn;
      // Log-density difference in score, keeping W and all other scores fixed.
      return n * std::log(r) - (r - 1.) * (.5 * a * (r + 1.) + b) -
             (x - v[i]) * (.5 * Q(i, i) * (x + v[i]) + c);
    };
    double next = v[i];
    if (test.size())
      next = test[p];
    else {
      double w = 2.5 / std::sqrt(double(n)), lo = v[i] - w * unif_rand(), hi = lo + w,
             lev = std::log(unif_rand());
      while (ll(lo) > lev)
        lo -= w;
      while (ll(hi) > lev)
        hi += w;
      for (int it = 0;; it++) {
        if (it >= 256)
          stop("centered slice");
        next = R::runif(lo, hi);
        if (ll(next) >= lev)
          break;
        if (next < v[i])
          lo = next;
        else
          hi = next;
      }
    }
    ratio[p] = ll(next);
    double dn = amplitude(next, tau, cap), r = d[i] / dn;
    for (int t = 0; t < n; t++) {
      u(t, i) *= r;
      z(t, i) *= r;
    }
    v[i] = next;
    d[i] = dn;
  }
  return List::create(_["f"] = z, _["score"] = v, _["d"] = d, _["logratio"] = ratio);
}

// One receiver at fixed a=h-mean(W). Whiten a conditional Gaussian guide,
// then evaluate every slice candidate against the exact Poisson-AR density.

namespace {
using Vec = std::vector<double>;
inline double scaleAt(double x, double tau, double cap) {
  const double a = std::tan(M_PI_2 * R::pnorm(-std::abs(x), 0., 1., 1, 0));
  return x > 0. ? cap * tau / std::hypot(tau, cap * a)
                : cap * tau * a / std::hypot(cap, tau * a);
}
struct Guide {
  int n, k;
  double rho, phi, ii;
  const double *obs, *off, *qt;
  Vec mean, hminus, bd, bo, hd, ho, M, bh, diag, upper, tmp, center, u, path;
  double logdet;
  Guide(int T, int K, double r, double p, const double *q)
      : n(T), k(K), rho(r), phi(p), qt(q), mean(T), hminus(T), bd(T), bo(T), hd(T), ho(T),
        M(T), bh(T), diag(T), upper(T), tmp(T), center(T), u(T), path(T) {
    for (int t = 0; t < n; t++) {
      hd[t] = 1. / sq(qt[t]) + (t + 1 < n ? sq(phi / qt[t + 1]) : 0.);
      ho[t] = t + 1 < n ? -phi / sq(qt[t + 1]) : 0.;
    }
  }
  double mul(const Vec &a, const Vec &b, const Vec &x, int t) {
    return a[t] * x[t] + (t ? b[t - 1] * x[t - 1] : 0.) + (t + 1 < n ? b[t] * x[t + 1] : 0.);
  }
  void prepare(double precision, const double *y, const double *o) {
    ii = precision;
    obs = y;
    off = o;
    const double b = n == 1 ? ii : ii / (1. - sq(rho));
    for (int t = 0; t < n; t++) {
      bd[t] = b * (t == 0 || t == n - 1 ? 1. : 1. + sq(rho));
      bo[t] = t + 1 < n ? -b * rho : 0.;
    }
    for (int t = 0; t < n; t++) {
      M[t] = mul(bd, bo, mean, t);
      bh[t] = mul(hd, ho, hminus, t);
    }
  }
  // R is upper bidiagonal. Fixed initialization and iteration count are
  // essential. The reverse operation must construct the same guide.
  void build(double d) {
    const double a = d / k;
    center = mean;
    for (int it = 0; it <= 4; it++) {
      logdet = 0.;
      for (int t = 0; t < n; t++) {
        const double mu = std::exp(std::min(35., off[t] + d * center[t]));
        const double b = bd[t] + sq(a) * hd[t] + sq(d) * mu;
        const double v = b - (t ? sq(upper[t - 1]) : 0.);
        if (!(v > 0. && std::isfinite(v)))
          stop("nonpositive guide precision");
        diag[t] = std::sqrt(v);
        upper[t] = (bo[t] + sq(a) * ho[t]) / diag[t];
        if (it == 4) {
          logdet += std::log(diag[t]);
          continue;
        }
        double rhs = M[t] - a * bh[t] + d * (obs[t] - mu) + sq(d) * mu * center[t];
        tmp[t] = (rhs - (t ? tmp[t - 1] * upper[t - 1] : 0.)) / diag[t];
      }
      if (it < 4) {
        for (int t = n - 1; t >= 0; t--) {
          tmp[t] = (tmp[t] - (t + 1 < n ? upper[t] * tmp[t + 1] : 0.)) / diag[t];
          center[t] += std::max(-2., std::min(2., tmp[t] - center[t]));
        }
      }
    }
  }
  void anchor(const double *z) {
    for (int t = 0; t < n; t++)
      u[t] = diag[t] * (z[t] - center[t]) +
             (t + 1 < n ? upper[t] * (z[t + 1] - center[t + 1]) : 0.);
  }
  double eval(double d) {
    double ll = -logdet;
    for (int t = n - 1; t >= 0; t--) {
      tmp[t] = (u[t] - (t + 1 < n ? upper[t] * tmp[t + 1] : 0.)) / diag[t];
      path[t] = tmp[t] + center[t];
    }
    double e0 = 0., g0 = 0.;
    for (int t = 0; t < n; t++) {
      const double e = hminus[t] + d * path[t] / k, g = path[t] - mean[t];
      double eta = off[t] + d * path[t];
      ll += obs[t] * eta - std::exp(eta) - .5 * sq((e - phi * e0) / qt[t]) -
            .5 * ii * (t ? sq(g - rho * g0) / (1. - sq(rho)) : sq(g));
      e0 = e;
      g0 = g;
    }
    return ll;
  }
};
} // namespace
// test contains proposed copula scores when auditing the deterministic map.
// [[Rcpp::export(name = ".agls_pathScale")]]
List agls_pathScale(NumericMatrix Z, NumericMatrix Q, NumericVector d0, double rho,
                    NumericVector v0, double tau, double cap, NumericVector h0, double phi,
                    NumericVector qt, NumericMatrix off, NumericMatrix Y, IntegerVector order,
                    NumericVector test) {
  const int k = Z.ncol(), n = Z.nrow(), p = order.size();
  if (k < 1 || n < 1 || Q.ncol() != k || Q.nrow() != k || d0.size() != k || v0.size() != k ||
      qt.size() != n || h0.size() != n || Y.nrow() != n || Y.ncol() != k || off.ncol() != k ||
      off.nrow() != n || !(std::abs(rho) < 1 && tau > 0 && cap > 0) ||
      (test.size() && test.size() != p))
    stop("invalid path arguments");
  for (double x : qt)
    if (!(x > 0.))
      stop("bad q");
  NumericMatrix z = clone(Z);
  NumericVector v = clone(v0), h = clone(h0), d = clone(d0), ratio(p), jac(p), evals(p);
  Guide G(n, k, rho, phi, qt.begin());
  for (int j = 0; j < p; j++) {
    if (order[j] < 1 || order[j] > k)
      stop("invalid receiver");
    int i = order[j] - 1;
    if (!(Q(i, i) > 0. && d[i] > 0.) ||
        std::abs(scaleAt(v[i], tau, cap) - d[i]) > d[i] * 1.e-8)
      stop("inconsistent path inputs");
    std::fill(G.mean.begin(), G.mean.end(), 0.);
    double cm = 0., sd = 1. / std::sqrt(Q(i, i));
    for (int a = 0; a < k; a++)
      if (a != i && Q(a, i) != 0.) {
        double w = -Q(a, i) / Q(i, i);
        cm += w * v[a];
        for (int t = 0; t < n; t++)
          G.mean[t] += w * z(t, a);
      }
    for (int t = 0; t < n; t++)
      G.hminus[t] = h[t] - d[i] * z(t, i) / k;
    G.prepare(Q(i, i), &Y(0, i), &off(0, i));
    G.build(d[i]);
    G.anchor(&z(0, i));
    const double ll = G.eval(d[i]), ld = G.logdet;
    if (!std::isfinite(ll))
      stop("invalid current path");
    double lo = 0., hi = 1., lev = ll + (test.size() ? 0. : std::log(unif_rand()));
    for (int it = 1;; it++) {
      if (it > 250)
        stop("path slice");
      double prob = test.size() ? 0. : R::runif(lo, hi);
      double nv = test.size() ? test[j] : cm + sd * R::qnorm(prob, 0., 1., 1, 0);
      double nd = scaleAt(nv, tau, cap);
      if (!(nd > 0. && std::isfinite(nd)))
        stop("invalid candidate scale");
      G.build(nd);
      double next = G.eval(nd);
      if (test.size() || next >= lev) {
        for (int t = 0; t < n; t++) {
          z(t, i) = G.path[t];
          h[t] = G.hminus[t] + nd * z(t, i) / k;
        }
        v[i] = nv;
        d[i] = nd;
        jac[j] = ld - G.logdet;
        ratio[j] = next - ll;
        evals[j] = it;
        break;
      }
      if (nv < v[i])
        lo = prob;
      else
        hi = prob;
    }
  }
  return List::create(_["f"] = z, _["h"] = h, _["d"] = d, _["score"] = v,
                      _["logratio"] = ratio, _["logjac"] = jac, _["evals"] = evals);
}
